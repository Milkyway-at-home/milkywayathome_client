/* Tests for the SIDM scatter step. Equation numbers refer to the SIDM halo
 * scattering spec (revision 7, 18 Nov 2026).
 *
 * Units: kpc, Gyr, structure mass units, G = 1. Every Monte Carlo check uses a
 * fixed seed, so a failure is reproducible.
 */

#include <math.h>
#include <stdio.h>
#include <string.h>

#include "milkyway_util.h"
#include "nbody_types.h"
#include "nbody_defaults.h"
#include "nbody_density.h"
#include "nbody_tree.h"

#define TEST_SEED 20261119u

static int failures = 0;

static void check(int ok, const char* what)
{
    printf("  %s: %s\n", ok ? "pass" : "FAIL", what);
    if (!ok)
        failures++;
}

static mwvector vec3(real x, real y, real z)
{
    mwvector v = mw_vec(x, y, z);
    return v;
}

static real nbSidmTestGaussian(dsfmt_t* prng)
{
    real u1 = mwXrandom(prng, 0.0, 1.0);
    real u2 = mwXrandom(prng, 0.0, 1.0);
    return mw_sqrt(-2.0 * mw_log(u1)) * mw_cos(2.0 * M_PI * u2);
}

/* A context for tests that step the SIDM loop directly. */
static NBodyCtx sidmTestCtx(void)
{
    NBodyCtx ctx = defaultNBodyCtx;
    ctx.timestep = 1.0e-3;
    ctx.timeEvolve = 1.0;
    ctx.nStep = 1000;
    ctx.useSIDM = TRUE;
    ctx.sidmNeighbors = 32;
    ctx.sidmRadius = 0.1;
    ctx.sidmCrossSection = 1.0 * NBODY_CM2_PER_G_TO_KPC2_PER_SMU;
    ctx.sidmDispersion = SidmDispersionConstant;
    ctx.sidmBeta = SidmBetaLudlow;
    ctx.sidmVelDisp = 1.0;
    ctx.potentialType = EXTERNAL_POTENTIAL_NONE;
    return ctx;
}

/* Milky Way-like NFW halo only (Halo.nfwmass), with scale radius 16 kpc. */
static void setNFWMassHalo(NBodyCtx* ctx)
{
    ctx->potentialType = EXTERNAL_POTENTIAL_DEFAULT;
    ctx->pot.sphere[0].type = NoSpherical;
    ctx->pot.disk.type = NoDisk;
    ctx->pot.disk2.type = NoDisk;
    ctx->pot.halo.type = NFWMassHalo;
    ctx->pot.halo.scaleLength = 16.0;
    ctx->pot.halo.mass = 1.96591393e6;
}

static Body* makeDarkBodies(int n)
{
    int i;
    Body* bodies = (Body*) mwCallocA((size_t) n, sizeof(Body));
    for (i = 0; i < n; i++)
    {
        Body b = EMPTY_BODY;
        b.bodynode.type = BODY(TRUE);   /* dark matter, type -1 */
        b.bodynode.id = i + 1;
        b.bodynode.mass = 1.0;
        bodies[i] = b;
    }
    return bodies;
}

/* Eq. 25: the draw has width sigma_r along rhat and sigma_t across it, zero
 * mean, and no radial-tangential correlation. */
static void testHaloDrawWidths(void)
{
    const int n = 1000000;
    const real sigmaR = 2.0, sigmaT = 0.5;
    mwvector pos = vec3(3.0, -4.0, 12.0);           /* |pos| = 13 */
    mwvector rhat = mw_mulvs(pos, 1.0 / 13.0);
    mwvector e1 = vec3(4.0 / 5.0, 3.0 / 5.0, 0.0);  /* perpendicular to rhat */
    mwvector e2 = mw_crossv(rhat, e1);
    real sr2 = 0.0, s12 = 0.0, s22 = 0.0, sr1 = 0.0, mr = 0.0;
    dsfmt_t prng;
    int i;

    printf("Halo draw widths (Eq. 25)\n");
    dsfmt_init_gen_rand(&prng, TEST_SEED);
    for (i = 0; i < n; i++)
    {
        mwvector u = nbSidmDrawHaloVelocity(&prng, pos, sigmaR, sigmaT);
        real ur = mw_dotv(u, rhat), u1 = mw_dotv(u, e1), u2 = mw_dotv(u, e2);
        mr += ur;
        sr2 += ur * ur;
        s12 += u1 * u1;
        s22 += u2 * u2;
        sr1 += ur * u1;
    }
    mr /= n; sr2 /= n; s12 /= n; s22 /= n; sr1 /= n;
    printf("    var_r = %.4f (want %.4f), var_t = %.4f, %.4f (want %.4f), cov = %.4f\n",
           sr2, sigmaR * sigmaR, s12, s22, sigmaT * sigmaT, sr1);
    check(fabs(sr2 / (sigmaR * sigmaR) - 1.0) < 0.01, "radial variance is sigma_r^2");
    check(fabs(s12 / (sigmaT * sigmaT) - 1.0) < 0.01, "first tangential variance is sigma_t^2");
    check(fabs(s22 / (sigmaT * sigmaT) - 1.0) < 0.01, "second tangential variance is sigma_t^2");
    check(fabs(sr1) < 0.01 && fabs(mr) < 0.01, "zero mean and no radial-tangential covariance");
}

/* Plan, Phase 2: at v = 0 the chosen halo partners have mean |v - u| = 1.880
 * sigma. Each draw is weighted by its scatter probability 1 - exp(-k |v - u|)
 * (Eq. 27 inside Eq. 28); a small k makes this E|u|^2 / E|u| = 3 / sqrt(8/pi). */
static void testHaloPartnerMean(void)
{
    const int n = 1000000;
    const real k = 1.0e-4;
    real wsum = 0.0, wwsum = 0.0;
    mwvector pos = vec3(10.0, 5.0, -3.0);
    dsfmt_t prng;
    int i;
    real mean, want = 3.0 / mw_sqrt(8.0 / M_PI);

    printf("Halo partner speed at v = 0 (Eqs. 25, 27)\n");
    dsfmt_init_gen_rand(&prng, TEST_SEED + 1);
    for (i = 0; i < n; i++)
    {
        mwvector u = nbSidmDrawHaloVelocity(&prng, pos, 1.0, 1.0);
        real w = mw_absv(u);
        real p = 1.0 - mw_exp(-k * w);
        wsum += p;
        wwsum += p * w;
    }
    mean = wwsum / wsum;
    printf("    partner <|v - u|> = %.4f sigma (want %.4f)\n", mean, want);
    check(fabs(mean / want - 1.0) < 0.003, "partner mean |v - u| is 1.880 sigma");
}

/* Expected <|v'|^2> after a halo kick from rest when partners are accepted
 * with P = 1 - exp(-k |u|) and u is Maxwellian with sigma = 1: half of the
 * accepted <|u|^2>, by numerical quadrature. */
static real expectedKickEnergy(real k)
{
    const int m = 200000;
    const real smax = 12.0, ds = smax / m;
    real num = 0.0, den = 0.0;
    int i;
    for (i = 1; i < m; i++)
    {
        real s = i * ds;
        real f = s * s * mw_exp(-0.5 * s * s) * (1.0 - mw_exp(-k * s));
        num += s * s * f;
        den += f;
    }
    return 0.5 * num / den;
}

/* End to end through nbSidmNeighbors: one dark particle at rest in an NFW halo
 * with constant sigma = 1. Partners are picked with probability proportional
 * to |v - u|, and the kick must use that same u, so after a halo scatter
 * <|v'|^2> = 1/2 <|u|^2>_accepted, about 2 sigma^2. A fresh draw for the kick
 * (the old behavior) gives 3/2 sigma^2. */
static void testHaloKickUsesSameDraw(void)
{
    const int trials = 200000;
    NBodyCtx ctx = sidmTestCtx();
    NBodyState st = EMPTY_NBODYSTATE;
    Body* bodies;
    mwvector pos = vec3(8.0, 0.0, 6.0);
    real rho, k, want;
    real sum = 0.0, sum2 = 0.0;
    int accepted = 0, i, statusOk = 1;

    printf("Halo kick reuses the drawn partner (Eq. 31)\n");
    setNFWMassHalo(&ctx);
    rho = nbHaloDensity(&ctx.pot, pos);
    /* k = kappa rho dt per unit speed; pick kappa so k = 0.05 */
    k = 0.05;
    ctx.sidmCrossSection = k / (rho * ctx.timestep);

    bodies = makeDarkBodies(1);
    setInitialNBodyState(&st, &ctx, bodies, 1);
    for (i = 0; i < trials; i++)
    {
        Pos(&st.bodytab[0]) = pos;
        Vel(&st.bodytab[0]) = vec3(0.0, 0.0, 0.0);
        if (nbStatusIsFatal(nbSidmNeighbors(&ctx, &st)))
        {
            statusOk = 0;
            break;
        }
        if (st.sidmScattered[0])
        {
            real v2 = mw_sqrv(Vel(&st.bodytab[0]));
            sum += v2;
            sum2 += v2 * v2;
            accepted++;
        }
    }
    check(statusOk, "SIDM step runs with an NFW halo");
    if (accepted > 1)
    {
        real mean = sum / accepted;
        real se = mw_sqrt((sum2 / accepted - mean * mean) / accepted);
        want = expectedKickEnergy(k);
        printf("    %d halo scatters, <|v'|^2> = %.4f +- %.4f (want %.4f; fresh draw gives about 1.5)\n",
               accepted, mean, se, want);
        check(fabs(mean - want) < 4.0 * se && fabs(mean / want - 1.0) < 0.05,
              "post-kick energy matches the partner that set the probability");
    }
    else
    {
        check(0, "halo scatters happened");
    }
    destroyNBodyState(&st);
}

/* A null potential has no halo channel and must draw nothing, so an isolated
 * particle leaves the SIDM generator untouched. */
static void testNullPotentialDrawsNothing(void)
{
    NBodyCtx ctx = sidmTestCtx();
    NBodyState st = EMPTY_NBODYSTATE;
    dsfmt_t before;
    int i, same = 1, statusOk = 1;

    printf("Null potential: no halo draw\n");
    setInitialNBodyState(&st, &ctx, makeDarkBodies(1), 1);
    Pos(&st.bodytab[0]) = vec3(1.0, 2.0, 3.0);
    Vel(&st.bodytab[0]) = vec3(10.0, 0.0, 0.0);
    for (i = 0; i < 100; i++)
    {
        before = st.sidmPrng;
        if (nbStatusIsFatal(nbSidmNeighbors(&ctx, &st)))
            statusOk = 0;
        if (memcmp(&before, &st.sidmPrng, sizeof(before)) != 0)
            same = 0;
    }
    check(statusOk, "SIDM step runs with no potential");
    check(same, "generator state unchanged by an isolated particle");
    destroyNBodyState(&st);
}

/* Only NFW halos (Halo.nfw, Halo.nfwmass) and the null potential run. */
static void testPotentialCheck(void)
{
    NBodyCtx ctx = sidmTestCtx();
    NBodyState st = EMPTY_NBODYSTATE;

    printf("Supported potentials\n");
    setInitialNBodyState(&st, &ctx, makeDarkBodies(1), 1);
    Pos(&st.bodytab[0]) = vec3(10.0, 0.0, 0.0);

    setNFWMassHalo(&ctx);
    check(!nbStatusIsFatal(nbSidmNeighbors(&ctx, &st)), "Halo.nfwmass runs");

    ctx.pot.halo.type = NFWHalo;
    ctx.pot.halo.vhalo = 150.0;
    check(!nbStatusIsFatal(nbSidmNeighbors(&ctx, &st)), "Halo.nfw runs");

    ctx.pot.halo.type = LogarithmicHalo;
    check(nbStatusIsFatal(nbSidmNeighbors(&ctx, &st)), "Halo.logarithmic stops the run");

    ctx.potentialType = EXTERNAL_POTENTIAL_CUSTOM_LUA;
    check(nbStatusIsFatal(nbSidmNeighbors(&ctx, &st)), "a Lua function potential stops the run");

    ctx.potentialType = EXTERNAL_POTENTIAL_NONE;
    check(!nbStatusIsFatal(nbSidmNeighbors(&ctx, &st)), "no potential runs");

    destroyNBodyState(&st);
}

/* N equal-mass dark particles uniform in the unit cube with Maxwellian
 * velocities of 1D dispersion sigma. Seeded, so two calls give the same box. */
static Body* makeUniformBox(int n, real sigma, uint32_t seed)
{
    Body* bodies = makeDarkBodies(n);
    dsfmt_t prng;
    int i;
    dsfmt_init_gen_rand(&prng, seed);
    for (i = 0; i < n; i++)
    {
        mwvector x, v;
        x = vec3(mwXrandom(&prng, 0.0, 1.0), mwXrandom(&prng, 0.0, 1.0), mwXrandom(&prng, 0.0, 1.0));
        v = vec3(sigma * nbSidmTestGaussian(&prng), sigma * nbSidmTestGaussian(&prng), sigma * nbSidmTestGaussian(&prng));
        Pos(&bodies[i]) = x;
        Vel(&bodies[i]) = v;
    }
    return bodies;
}

/* Plan, Phase 3: in a uniform box the scatter rate per particle matches
 * Eq. 3, kappa rho <|v_i - v_j|> dt, within 5% at k = 16, 32 and 64. Elastic
 * scatters keep the velocities Maxwellian, and the SIDM step does not move
 * particles, so the box stays the same while the step repeats. Only particles
 * at least 2.5 neighbor radii from every face are counted, so they and every
 * neighbor that can pick them see a full sphere. */
static void testUniformBoxRate(int k)
{
    const int n = 20000, steps = 200;
    const real sigma = 1.0, target = 0.01;   /* about this many scatters per particle per step */
    NBodyCtx ctx = sidmTestCtx();
    NBodyState st = EMPTY_NBODYSTATE;
    real rk = mw_cbrt(3.0 * 64 / (4.0 * M_PI * (real) n));
    real margin = 2.5 * rk, outer = margin - 1.5 * rk;
    int* inside = (int*) mwCallocA((size_t) n, sizeof(int));
    int nInside = 0, nNear = 0, flags = 0, i, s, statusOk = 1;
    real vsum2 = 0.0, rhoLocal, meanRel, rate, measured, se;
    char what[128];

    printf("Uniform box, k = %d (Eqs. 3, 5)\n", k);
    ctx.sidmNeighbors = (unsigned int) k;
    ctx.sidmRadius = 0.3;                  /* well past the k-th neighbor: lists are full */
    ctx.sidmCrossSection = target / ((real) n * 4.0 * sigma / mw_sqrt(M_PI) * ctx.timestep);

    setInitialNBodyState(&st, &ctx, makeUniformBox(n, sigma, TEST_SEED + 2), n);
    for (i = 0; i < n; i++)
    {
        mwvector x = Pos(&st.bodytab[i]);
        inside[i] = X(x) > margin && X(x) < 1.0 - margin
                 && Y(x) > margin && Y(x) < 1.0 - margin
                 && Z(x) > margin && Z(x) < 1.0 - margin;
        nInside += inside[i];
        nNear += X(x) > outer && X(x) < 1.0 - outer
              && Y(x) > outer && Y(x) < 1.0 - outer
              && Z(x) > outer && Z(x) < 1.0 - outer;
        vsum2 += mw_sqrv(Vel(&st.bodytab[i]));
    }
    /* Exact rate (Eq. 3) from this sample: the density of the region the
     * counted particles and their neighbors occupy, and the sample's own
     * dispersion. A random box is a few percent denser or thinner in places,
     * and the scatter rate follows the local density. */
    rhoLocal = (real) nNear / cube(1.0 - 2.0 * outer);
    meanRel = 4.0 * mw_sqrt(vsum2 / (3.0 * n)) / mw_sqrt(M_PI);
    rate = ctx.sidmCrossSection * rhoLocal * meanRel * ctx.timestep;
    for (s = 0; s < steps; s++)
    {
        if (nbStatusIsFatal(nbSidmNeighbors(&ctx, &st)))
        {
            statusOk = 0;
            break;
        }
        for (i = 0; i < n; i++)
            flags += inside[i] && st.sidmScattered[i];
    }
    measured = (real) flags / ((real) nInside * steps) / rate;
    se = mw_sqrt((real) flags) / ((real) nInside * steps) / rate;
    printf("    %d interior particles, local density %.4g x mean, %d scatters: rate = %.3f +- %.3f x exact\n",
           nInside, rhoLocal / n, flags, measured, se);
    snprintf(what, sizeof(what), "rate within 5%% of kappa rho <|dv|> dt at k = %d", k);
    check(statusOk && fabs(measured - 1.0) < 0.05, what);
    mwFreeA(inside);
    destroyNBodyState(&st);
}

/* Same seed, same box: two runs give bit-identical velocities. */
static void testReproducible(void)
{
    const int n = 4000;
    NBodyCtx ctx = sidmTestCtx();
    NBodyState a = EMPTY_NBODYSTATE, b = EMPTY_NBODYSTATE;
    int s, same = 1;

    printf("Reproducibility\n");
    ctx.sidmCrossSection = 0.05 / ((real) n * 2.26 * ctx.timestep);
    setInitialNBodyState(&a, &ctx, makeUniformBox(n, 1.0, TEST_SEED + 3), n);
    setInitialNBodyState(&b, &ctx, makeUniformBox(n, 1.0, TEST_SEED + 3), n);
    for (s = 0; s < 20; s++)
    {
        nbSidmNeighbors(&ctx, &a);
        nbSidmNeighbors(&ctx, &b);
    }
    for (s = 0; s < n; s++)
    {
        if (memcmp(&Vel(&a.bodytab[s]), &Vel(&b.bodytab[s]), sizeof(mwvector)) != 0)
            same = 0;
    }
    check(same, "same seed gives identical velocities after 20 steps");
    destroyNBodyState(&a);
    destroyNBodyState(&b);
}

int main(void)
{
    testHaloDrawWidths();
    testHaloPartnerMean();
    testHaloKickUsesSameDraw();
    testNullPotentialDrawsNothing();
    testPotentialCheck();
    testUniformBoxRate(16);
    testUniformBoxRate(32);
    testUniformBoxRate(64);
    testReproducible();

    if (failures)
        printf("%d SIDM check(s) failed\n", failures);
    else
        printf("All SIDM checks passed\n");
    return failures != 0;
}
