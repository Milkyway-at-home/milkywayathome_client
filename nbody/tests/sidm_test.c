/* Tests for the SIDM scatter step.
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
#include "nbody_potential.h"
#include "nbody_sidm_jeans.h"
#include "nbody_tree.h"

/* The diagnostics checks compare exact sentinel values (0 and -1). */
#if defined(__GNUC__) && !defined(__INTEL_COMPILER)
#pragma GCC diagnostic ignored "-Wfloat-equal"
#endif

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

/* The halo draw has width sigma_r along rhat and sigma_t across it, zero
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

    printf("Halo draw widths\n");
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

/* At v = 0 the chosen halo partners have mean |v - u| = 1.880
 * sigma. Each draw is weighted by its scatter probability 1 - exp(-k |v - u|);
 * a small k makes this E|u|^2 / E|u| = 3 / sqrt(8/pi). */
static void testHaloPartnerMean(void)
{
    const int n = 1000000;
    const real k = 1.0e-4;
    real wsum = 0.0, wwsum = 0.0;
    mwvector pos = vec3(10.0, 5.0, -3.0);
    dsfmt_t prng;
    int i;
    real mean, want = 3.0 / mw_sqrt(8.0 / M_PI);

    printf("Halo partner speed at v = 0\n");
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

    printf("Halo kick reuses the drawn partner\n");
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

/* In a uniform box the scatter rate per particle matches
 * kappa rho <|v_i - v_j|> dt, within 5% at k = 16, 32 and 64. Elastic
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

    printf("Uniform box, k = %d\n", k);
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
    /* Exact rate from this sample: the density of the region the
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

/* The per-body diagnostics written to the body output follow their rules:
 * codes are 0/1/2 and neighbor scatters come in pairs; -1 for P and the
 * neighbor count marks exactly the partners hit before their own turn; the
 * halo energy is nonzero only for halo scatters; baryons are all 0. A strong
 * halo channel and dense box make all cases common. */
static void testDiagnostics(void)
{
    const int n = 4000, nBaryon = 200;
    NBodyCtx ctx = sidmTestCtx();
    NBodyState st = EMPTY_NBODYSTATE;
    Body* bodies = makeUniformBox(n, 1.0, TEST_SEED + 4);
    int i, s, pairs = 0, partners = 0, halo = 0, turns = 0, ok = 1;

    printf("Per-body diagnostics (output columns)\n");
    for (i = 0; i < nBaryon; i++)
        bodies[i].bodynode.type = BODY(FALSE);   /* baryon, type +1 */
    for (i = 0; i < n; i++)                      /* move the box into an NFW halo */
        Pos(&bodies[i]) = mw_addv(Pos(&bodies[i]), vec3(10.0, 0.0, 0.0));
    setNFWMassHalo(&ctx);
    ctx.sidmCrossSection = 0.05 / ((real) n * 2.26 * ctx.timestep);
    setInitialNBodyState(&st, &ctx, bodies, n);

    for (s = 0; s < 5; s++)
    {
        int ones = 0;
        if (nbStatusIsFatal(nbSidmNeighbors(&ctx, &st)))
            ok = 0;
        for (i = 0; i < n; i++)
        {
            int code = st.sidmScattered[i], nn = st.sidmNeighborCount[i];
            real p = st.sidmScatterProb[i], dE = st.sidmHaloDeltaE[i];
            if (i < nBaryon)
            {
                ok = ok && code == 0 && nn == 0 && p == 0.0 && dE == 0.0;
                continue;
            }
            ok = ok && code >= 0 && code <= 2;
            ones += code == 1;
            if (p < 0.0)
            {
                /* never took a turn: must have been hit as a partner */
                ok = ok && p == -1.0 && nn == -1 && code == 1 && dE == 0.0;
                partners++;
            }
            else
            {
                ok = ok && p < 1.0 && nn >= 0;
                turns++;
            }
            if (code == 2)
                halo++;
            else
                ok = ok && dE == 0.0;
        }
        ok = ok && ones % 2 == 0;
        pairs += ones / 2;
    }
    printf("    %d turns, %d neighbor pairs, %d partners hit before their turn, %d halo scatters\n",
           turns, pairs, partners, halo);
    check(ok && pairs > 0 && partners > 0 && halo > 0, "codes, -1 markers, halo energy and baryons follow the rules");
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

/* The SIDM stream comes from the run seed with its own label (nbSidmSeed):
 * the same seed gives the same draws, but never the draws of
 * DSFMT.create(seed), which the workunit uses to build the bodies. */
static void testOwnStream(void)
{
    const uint32_t seed = 54231651u;
    NBodyCtx ctx = sidmTestCtx();
    NBodyState a = EMPTY_NBODYSTATE, b = EMPTY_NBODYSTATE, fresh = EMPTY_NBODYSTATE;
    dsfmt_t workunit;
    int i, same = 1, shared = 0, defaultSame = 1;

    printf("SIDM random stream\n");
    nbSidmSeed(&a, seed);
    nbSidmSeed(&b, seed);
    dsfmt_init_gen_rand(&workunit, seed);   /* what DSFMT.create(seed) does */
    for (i = 0; i < 1000; i++)
    {
        double x = dsfmt_genrand_open_open(&a.sidmPrng);
        double y = dsfmt_genrand_open_open(&b.sidmPrng);
        double w = dsfmt_genrand_open_open(&workunit);
        if (memcmp(&x, &y, sizeof(x)) != 0)
            same = 0;
        if (memcmp(&x, &w, sizeof(x)) == 0)
            shared++;
    }
    check(same, "same seed gives the same SIDM draws");
    check(shared == 0, "SIDM draws differ from DSFMT.create(seed) at each of the first 1000");

    setInitialNBodyState(&fresh, &ctx, makeDarkBodies(1), 1);
    nbSidmSeed(&a, NBODY_SIDM_DEFAULT_SEED);
    for (i = 0; i < 100; i++)
    {
        double x = dsfmt_genrand_open_open(&a.sidmPrng);
        double y = dsfmt_genrand_open_open(&fresh.sidmPrng);
        if (memcmp(&x, &y, sizeof(x)) != 0)
            defaultSame = 0;
    }
    check(defaultSame, "a new state starts from the default seed with the SIDM label");
    destroyNBodyState(&fresh);
}

/* The sample workunit's Milky Way: Hernquist bulge, Miyamoto-Nagai disk and
 * Halo.nfwmass (for_developers.lua). */
static Potential milkyWay(void)
{
    Potential pot = EMPTY_POTENTIAL;
    pot.sphere[0].type = HernquistSpherical;
    pot.sphere[0].mass = 20243.9650;
    pot.sphere[0].scale = 0.442;
    pot.disk.type = MiyamotoNagaiDisk;
    pot.disk.mass = 305908.804;
    pot.disk.scaleLength = 3.0;
    pot.disk.scaleHeight = 0.28;
    pot.disk2.type = NoDisk;
    pot.halo.type = NFWMassHalo;
    pot.halo.scaleLength = 16.0;
    pot.halo.mass = 1.96591393e6;
    return pot;
}

static Potential nfwOnly(void)
{
    Potential pot = milkyWay();
    pot.sphere[0].type = NoSpherical;
    pot.disk.type = NoDisk;
    return pot;
}

static mwvector atAngle(real r, real thetaDeg)
{
    real th = thetaDeg * M_PI / 180.0;
    return vec3(r * mw_sin(th), 0.0, r * mw_cos(th));
}

/* Li2(-x) = -integral_0^x ln(1 + u) / u du, by Simpson's rule. */
static real dilogNeg(real x)
{
    const int m = 20000;
    real h = x / m, sum = 1.0 + mw_log1p(x) / x;   /* integrand is 1 at u = 0 */
    int i;
    for (i = 1; i < m; i++)
    {
        real u = i * h;
        sum += (i % 2 ? 4.0 : 2.0) * mw_log1p(u) / u;
    }
    return -sum * h / 3.0;
}

/* Isotropic NFW (Lokas & Mamon 2001, Eq. 14), G = 1, written with
 * rho_s = M / (4 pi r_s^3) for Halo.nfwmass and x = r / r_s. */
static real lokasMamonSigma(const Halo* h, real r)
{
    real rs = h->scaleLength, x = r / rs;
    real rhoS = h->mass / (4.0 * M_PI * cube(rs));
    real l1x = mw_log1p(x);
    real br = M_PI * M_PI - mw_log(x) - 1.0 / x - 1.0 / sqr(1.0 + x) - 6.0 / (1.0 + x)
            + (1.0 + 1.0 / sqr(x) - 4.0 / x - 2.0 / (1.0 + x)) * l1x
            + 3.0 * sqr(l1x) + 6.0 * dilogNeg(x);
    return mw_sqrt(4.0 * M_PI * rhoS * sqr(rs) * 0.5 * x * sqr(1.0 + x) * br);
}

/* Independent fine reference for sigma_r at (r, theta): the Jeans integral
 * on 40001 log-spaced points out to 10^5 kpc. */
static real referenceSigma(const Potential* pot, SidmBeta law, real r, real thetaDeg)
{
    const int m = 40000;
    const real rEnd = 1.0e5;
    real dl = mw_log(rEnd / r) / m;
    real lam = 0.0, integral = 0.0, rs = pot->halo.scaleLength;
    real prevBeta = 0.0, prevF = 0.0;
    int i;
    for (i = 0; i <= m; i++)
    {
        real ri = r * mw_exp(i * dl);
        mwvector x = atAngle(ri, thetaDeg);
        real g = -mw_dotv(nbExtAcceleration(pot, x, 0.0), x) / ri;
        real beta = nbSidmBeta(law, -1.0 - 2.0 * ri / (rs + ri));
        real F;
        if (i > 0)
            lam += (prevBeta + beta) * dl;
        F = mw_exp(lam) * nbHaloDensity(pot, x) * g * ri;
        if (i > 0)
            integral += 0.5 * dl * (prevF + F);
        prevBeta = beta;
        prevF = F;
    }
    return mw_sqrt(integral / nbHaloDensity(pot, atAngle(r, thetaDeg)));
}

static void testBetaLaws(void)
{
    const real gammas[3] = { -1.0, -2.0, -3.0 };
    const real hs[3] = { 0.040, 0.240, 0.440 };
    const real ludlow[3] = { 0.037, 0.244, 0.304 };
    int i, ok = 1;

    printf("Anisotropy laws\n");
    for (i = 0; i < 3; i++)
    {
        real b1 = nbSidmBeta(SidmBetaHansenStadel, gammas[i]);
        real b2 = nbSidmBeta(SidmBetaLudlow, gammas[i]);
        real b3 = nbSidmBeta(SidmBetaZero, gammas[i]);
        printf("    gamma = %g: hansen-stadel %.4f, ludlow %.4f, zero %.1f\n", gammas[i], b1, b2, b3);
        ok = ok && fabs(b1 - hs[i]) < 6e-4 && fabs(b2 - ludlow[i]) < 6e-4 && b3 == 0.0 && b2 < 1.0 && b1 < 1.0;
    }
    check(ok, "beta matches the spec's table and stays below 1");
}

/* The grid at the context's default size (sidmJeansRmax, sidmJeansRows,
 * sidmJeansRays; sized by sidm_figures/jeans_grid_size.py). */
static NBodySidmJeansGrid* defaultJeansGrid(const Potential* pot, SidmBeta law, NBodyStatus* rc)
{
    return nbSidmJeansBuild(pot, law, defaultNBodyCtx.sidmJeansRmax, (int) defaultNBodyCtx.sidmJeansRows,
                            (int) defaultNBodyCtx.sidmJeansRays, 0.0, rc);
}

/* The isotropic NFW-only grid matches Lokas & Mamon (2001)
 * to 0.1%, measured between grid points. */
static void testJeansLokasMamon(void)
{
    const real radii[] = { 1.0, 3.3, 10.0, 15.0, 23.7, 37.0, 50.0, 75.0, 100.0, 150.0 };
    const real angles[] = { 0.0, 45.0, 90.0 };
    Potential pot = nfwOnly();
    NBodyStatus rc;
    NBodySidmJeansGrid* grid = defaultJeansGrid(&pot, SidmBetaZero, &rc);
    real worst = 0.0;
    size_t i, j;

    printf("Jeans grid vs Lokas & Mamon, isotropic NFW only\n");
    if (!grid)
    {
        check(0, "grid builds");
        return;
    }
    for (i = 0; i < sizeof(radii) / sizeof(radii[0]); i++)
    {
        real want = lokasMamonSigma(&pot.halo, radii[i]);
        for (j = 0; j < sizeof(angles) / sizeof(angles[0]); j++)
        {
            real sr, st;
            nbSidmJeansLookup(grid, atAngle(radii[i], angles[j]), &sr, &st);
            worst = mw_fmax(worst, fabs(sr / want - 1.0));
            if (j == 2)
                printf("    r = %6.1f kpc: grid %.4f, closed form %.4f km/s (%+.4f%%), sigma_t/sigma_r = %.4f\n",
                       radii[i], sr * 0.977792, want * 0.977792, 100.0 * (sr / want - 1.0), st / sr);
        }
    }
    printf("    worst error %.4f%%\n", 100.0 * worst);
    check(worst < 1.0e-3, "within 0.1% of the closed form at 1-150 kpc");
    nbSidmJeansFree(grid);
}

/* Worst relative error of an nR x nTheta grid (edge at the default) against
 * the fine reference, over the given radii and latitudes b = 90 deg - theta. */
static real jeansGridError(const Potential* pot, SidmBeta law, int nR, int nTheta,
                           const real* radii, size_t nRadii, const real* lats, size_t nLats)
{
    NBodyStatus rc;
    NBodySidmJeansGrid* grid = nbSidmJeansBuildSized(pot, law, 0.0, nR, nTheta, SIDM_JEANS_RMIN,
                                                     defaultNBodyCtx.sidmJeansRmax, 0.0, &rc);
    real worst = 0.0;
    size_t i, j;
    if (!grid)
        return 1.0;
    for (i = 0; i < nRadii; i++)
    {
        for (j = 0; j < nLats; j++)
        {
            real sr, st, want = referenceSigma(pot, law, radii[i], 90.0 - lats[j]);
            nbSidmJeansLookup(grid, atAngle(radii[i], 90.0 - lats[j]), &sr, &st);
            worst = mw_fmax(worst, fabs(sr / want - 1.0));
        }
    }
    nbSidmJeansFree(grid);
    return worst;
}

/* The default size keeps the grid's error in sigma_r below 1e-4 for the sample
 * Milky Way with every beta law, just above the disk as well as away from it.
 * The zero law needs the most rows and sets the default. */
static void testJeansDefaultSize(void)
{
    const real radii[] = { 1.0, 5.0, 10.0, 15.0, 23.7, 30.0, 50.0, 75.0, 100.0, 150.0 };
    const real lats[] = { 0.0, 0.5, 1.0, 2.0, 30.0, 60.0, 90.0 };
    const SidmBeta laws[3] = { SidmBetaLudlow, SidmBetaHansenStadel, SidmBetaZero };
    const char* names[3] = { "ludlow", "hansen-stadel", "zero" };
    Potential pot = milkyWay();
    real worst = 0.0;
    int l;

    printf("Jeans grid at the default size (edge %g kpc, %u rows, %u rays), Milky Way\n",
           defaultNBodyCtx.sidmJeansRmax, defaultNBodyCtx.sidmJeansRows, defaultNBodyCtx.sidmJeansRays);
    for (l = 0; l < 3; l++)
    {
        real e = jeansGridError(&pot, laws[l], (int) defaultNBodyCtx.sidmJeansRows,
                                (int) defaultNBodyCtx.sidmJeansRays, radii, sizeof(radii) / sizeof(radii[0]),
                                lats, sizeof(lats) / sizeof(lats[0]));
        printf("    %-13s worst error %.4f%% at 1-150 kpc, latitudes 0-90 deg\n", names[l], 100.0 * e);
        worst = mw_fmax(worst, e);
    }
    check(worst < 1.0e-4, "within 1e-4 of the fine reference for all three beta laws");
}

/* The trapezoid error falls as the square of the step: a third of the step
 * cuts it about 9 times. Measured on the rays (pole and plane), where only
 * the radial step matters. */
static void testJeansConvergence(void)
{
    const real radii[] = { 1.0, 5.0, 10.0, 15.0, 23.7, 30.0, 50.0, 75.0, 100.0, 150.0 };
    const real lats[] = { 0.0, 90.0 };
    const int n = (int) defaultNBodyCtx.sidmJeansRows - 1;
    const int rays = (int) defaultNBodyCtx.sidmJeansRays;
    Potential pot = milkyWay();
    real e[3];

    printf("Jeans grid convergence, Milky Way, ludlow beta\n");
    e[0] = jeansGridError(&pot, SidmBetaLudlow, n / 3 + 1, rays, radii, 10, lats, 2);
    e[1] = jeansGridError(&pot, SidmBetaLudlow, n + 1, rays, radii, 10, lats, 2);
    e[2] = jeansGridError(&pot, SidmBetaLudlow, 3 * n + 1, rays, radii, 10, lats, 2);
    printf("    worst error on the rays: %.5f%% (%d rows), %.5f%% (%d rows), %.5f%% (%d rows)\n",
           100.0 * e[0], n / 3 + 1, 100.0 * e[1], n + 1, 100.0 * e[2], 3 * n + 1);
    check(e[0] > 6.0 * e[1] && e[1] > 6.0 * e[2], "a third of the step cuts the error about 9 times");
}

/* The sum past the edge stops at the first step that adds nothing to it: every
 * row agrees with a sum carried on to 1e14 kpc to within a few units of the
 * last place, far below the grid's own error of about 1e-4. */
static void testJeansZeroGain(void)
{
    const int nR = (int) defaultNBodyCtx.sidmJeansRows;
    const int nT = (int) defaultNBodyCtx.sidmJeansRays;
    const real edge = defaultNBodyCtx.sidmJeansRmax;
    Potential pot = milkyWay();
    NBodyStatus rc;
    NBodySidmJeansGrid* a = nbSidmJeansBuildSized(&pot, SidmBetaLudlow, 0.0, nR, nT, SIDM_JEANS_RMIN, edge,
                                                  0.0, &rc);
    NBodySidmJeansGrid* b = nbSidmJeansBuildSized(&pot, SidmBetaLudlow, 0.0, nR, nT, SIDM_JEANS_RMIN, edge,
                                                  1.0e14, &rc);
    real worst = 0.0;
    int i;

    printf("Jeans sum past the edge, Milky Way, ludlow beta\n");
    if (!a || !b)
    {
        check(0, "grids build");
        nbSidmJeansFree(a);
        nbSidmJeansFree(b);
        return;
    }
    for (i = 0; i < nR * nT; i++)
        worst = mw_fmax(worst, fabs(a->sigmaR[i] - b->sigmaR[i]) / (REAL_EPSILON * fabs(b->sigmaR[i])));
    printf("    stops after %d-%d points per ray (%d-%d past the edge), out to %.3g kpc\n",
           a->nSumMin, a->nSumMax, a->nSumMin - nR, a->nSumMax - nR, a->rSumMax);
    printf("    largest difference from a sum carried to 1e14 kpc: %.1f units of 2^-52\n", worst);
    check(worst <= 16.0, "every row matches the sum to 1e14 kpc to within 16 units of 2^-52");
    check(a->rSumMax > 1.0e6, "the sum runs far past the edge before it stops");
    nbSidmJeansFree(a);
    nbSidmJeansFree(b);
}

/* With the full Milky Way and ludlow beta: the values match the spec's own
 * table, the edge row matches the reference, and lookups past the edge are
 * flagged. */
static void testJeansMilkyWay(void)
{
    /* Spec table: r, sigma_r disk plane, sigma_r z-axis (km/s), beta (ludlow) */
    const real table[4][4] = {
        { 10.0, 160.8, 151.9, 0.208 },
        { 20.0, 138.9, 135.6, 0.257 },
        { 50.0, 113.3, 112.6, 0.288 },
        { 100.0, 95.0, 94.8, 0.297 },
    };
    const real edge = defaultNBodyCtx.sidmJeansRmax;
    Potential pot = milkyWay();
    NBodyStatus rc;
    NBodySidmJeansGrid* grid;
    real worstTable = 0.0, worstEdge = 0.0, sr, st;
    size_t i;

    printf("Jeans grid, Milky Way potential, ludlow beta\n");
    grid = defaultJeansGrid(&pot, SidmBetaLudlow, &rc);
    if (!grid)
    {
        check(0, "grid builds");
        return;
    }

    for (i = 0; i < 4; i++)
    {
        real srPlane, srAxis, beta;
        nbSidmJeansLookup(grid, atAngle(table[i][0], 90.0), &srPlane, &st);
        beta = 1.0 - sqr(st / srPlane);
        nbSidmJeansLookup(grid, atAngle(table[i][0], 0.0), &srAxis, &st);
        printf("    r = %5.1f: plane %.1f (spec %.1f), axis %.1f (spec %.1f) km/s, beta %.3f (spec %.3f)\n",
               table[i][0], srPlane * 0.977792, table[i][1], srAxis * 0.977792, table[i][2], beta, table[i][3]);
        worstTable = mw_fmax(worstTable, fabs(srPlane * 0.977792 / table[i][1] - 1.0));
        worstTable = mw_fmax(worstTable, fabs(srAxis * 0.977792 / table[i][2] - 1.0));
        worstTable = mw_fmax(worstTable, fabs(beta - table[i][3]) / table[i][3]);
    }
    check(worstTable < 2.0e-3, "matches the spec's sigma_r and beta table within 0.2%");

    for (i = 0; i < 2; i++)
    {
        real theta = i == 0 ? 0.0 : 90.0;
        real want = referenceSigma(&pot, SidmBetaLudlow, edge, theta);
        nbSidmJeansLookup(grid, atAngle(edge, theta), &sr, &st);
        worstEdge = mw_fmax(worstEdge, fabs(sr / want - 1.0));
        printf("    edge row r = %g, theta = %g: grid %.4f, reference %.4f km/s (%+.4f%%)\n",
               edge, theta, sr * 0.977792, want * 0.977792, 100.0 * (sr / want - 1.0));
    }
    check(worstEdge < 1.0e-4, "edge row within 1e-4 of the reference");
    check(!nbSidmJeansLookup(grid, atAngle(149.0, 45.0), &sr, &st)
          && !nbSidmJeansLookup(grid, atAngle(edge, 45.0), &sr, &st)
          && nbSidmJeansLookup(grid, atAngle(151.0, 45.0), &sr, &st)
          && nbSidmJeansLookup(grid, atAngle(200.0, 45.0), &sr, &st),
          "lookup flags positions beyond the edge, not at or inside it");

    /* beta is the law's exact value at the position, also between rows. */
    {
        mwvector x = vec3(20.0, 0.0, 10.0);
        real r = mw_absv(x), want = nbSidmBeta(SidmBetaLudlow, -1.0 - 2.0 * r / (pot.halo.scaleLength + r));
        nbSidmJeansLookup(grid, x, &sr, &st);
        check(fabs((1.0 - sqr(st / sr)) - want) < 1.0e-12, "lookup's beta is the law's exact value between rows");
    }

    /* z < 0 folds onto z > 0, and the potential is axisymmetric. */
    {
        real a, b, c, d;
        nbSidmJeansLookup(grid, vec3(20.0, 0.0, 9.0), &a, &d);
        nbSidmJeansLookup(grid, vec3(20.0, 0.0, -9.0), &b, &d);
        nbSidmJeansLookup(grid, vec3(0.0, 20.0, 9.0), &c, &d);
        check(fabs(a / b - 1.0) < 1e-15 && fabs(a / c - 1.0) < 1e-12, "lookup folds z and ignores azimuth");
    }
    nbSidmJeansFree(grid);
}

/* The default path end to end: a SIDM step with the Milky Way builds the grid
 * once and keeps it; a null potential builds nothing; a particle beyond the
 * grid's edge sets off the once-per-run warning. */
static void testJeansInStep(void)
{
    NBodyCtx ctx = sidmTestCtx();
    NBodyState st = EMPTY_NBODYSTATE;
    struct NBodySidmJeansGrid* first;
    mwbool warnedBefore;
    int ok;

    printf("Jeans path in the SIDM step\n");
    ctx.sidmDispersion = SidmDispersionJeans;
    setInitialNBodyState(&st, &ctx, makeDarkBodies(2), 2);
    Pos(&st.bodytab[0]) = vec3(20.0, 0.0, 5.0);
    Pos(&st.bodytab[1]) = vec3(200.0, 0.0, 0.0);

    nbSidmNeighbors(&ctx, &st);
    check(st.sidmJeans == NULL, "no grid with a null potential");
    warnedBefore = nbSidmJeansEdgeWarned();

    ctx.potentialType = EXTERNAL_POTENTIAL_DEFAULT;
    ctx.pot = milkyWay();
    ok = !nbStatusIsFatal(nbSidmNeighbors(&ctx, &st));
    first = st.sidmJeans;
    ok = ok && !nbStatusIsFatal(nbSidmNeighbors(&ctx, &st));
    check(ok && first != NULL && st.sidmJeans == first, "grid built at the first step and kept");
    check(!warnedBefore && nbSidmJeansEdgeWarned(), "a particle beyond the grid's edge sets off the warning");
    destroyNBodyState(&st);
}

/* With no argument every group runs. "halo", "box", "output" or "jeans" runs one. */
int main(int argc, char** argv)
{
    const char* only = argc > 1 ? argv[1] : NULL;
#define RUN_GROUP(name) (!only || strcmp(only, name) == 0)

    if (RUN_GROUP("halo"))
    {
        testHaloDrawWidths();
        testHaloPartnerMean();
        testHaloKickUsesSameDraw();
        testNullPotentialDrawsNothing();
        testPotentialCheck();
    }
    if (RUN_GROUP("box"))
    {
        testUniformBoxRate(16);
        testUniformBoxRate(32);
        testUniformBoxRate(64);
        testReproducible();
        testOwnStream();
    }
    if (RUN_GROUP("box") || RUN_GROUP("output"))
    {
        testDiagnostics();
    }
    if (RUN_GROUP("jeans"))
    {
        testBetaLaws();
        testJeansLokasMamon();
        testJeansMilkyWay();
        testJeansDefaultSize();
        testJeansConvergence();
        testJeansZeroGain();
        testJeansInStep();
    }

    if (failures)
        printf("%d SIDM check(s) failed\n", failures);
    else
        printf("All SIDM checks passed\n");
    return failures != 0;
}
