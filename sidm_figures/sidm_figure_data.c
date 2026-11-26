/* Data for the SIDM write-up figures (input to make_sidm_figures.py). Every number comes from the SIDM
 * functions in libnbody (the same code milkyway_nbody runs), called directly.
 * Usage: sidm_figure_data OUTDIR [group ...]; groups: jeans halo thermal box pair
 * halorate. Units: kpc, Gyr, SMU, G = 1. */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "milkyway_util.h"
#include "nbody_types.h"
#include "nbody_defaults.h"
#include "nbody_density.h"
#include "nbody_potential.h"
#include "nbody_sidm_jeans.h"
#include "nbody_tree.h"

#if defined(__GNUC__) && !defined(__INTEL_COMPILER)
#pragma GCC diagnostic ignored "-Wfloat-equal"
#endif

#define SEED 20261119u
#define KMS 0.977792  /* km/s per kpc/Gyr */

static const char* outDir = ".";

static FILE* openOut(const char* name)
{
    char path[1024];
    FILE* f;
    snprintf(path, sizeof(path), "%s/%s", outDir, name);
    f = fopen(path, "w");
    if (!f)
    {
        perror(path);
        exit(1);
    }
    return f;
}

static mwvector vec3(real x, real y, real z)
{
    mwvector v = mw_vec(x, y, z);
    return v;
}

static real gaussian(dsfmt_t* prng)
{
    real u1 = mwXrandom(prng, 0.0, 1.0);
    real u2 = mwXrandom(prng, 0.0, 1.0);
    return mw_sqrt(-2.0 * mw_log(u1)) * mw_cos(2.0 * M_PI * u2);
}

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

static real inwardG(const Potential* pot, mwvector x)
{
    return -mw_dotv(nbExtAcceleration(pot, x, 0.0), x) / mw_absv(x);
}

static real dilogNeg(real x)
{
    const int m = 20000;
    real h = x / m, sum = 1.0 + mw_log1p(x) / x;
    int i;
    for (i = 1; i < m; i++)
    {
        real u = i * h;
        sum += (i % 2 ? 4.0 : 2.0) * mw_log1p(u) / u;
    }
    return -sum * h / 3.0;
}

/* Lokas & Mamon (2001) Eq. 14, isotropic NFW, G = 1. */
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

/* The Jeans integral from r to rEnd on m log-spaced points (trapezoid), with
 * lambda measured from r. Returns rho sigma_r^2 (the integral itself). */
static real jeansIntegral(const Potential* pot, SidmBeta law, real r, real thetaDeg, real rEnd, int m)
{
    real dl = mw_log(rEnd / r) / m;
    real lam = 0.0, integral = 0.0, rs = pot->halo.scaleLength;
    real prevBeta = 0.0, prevF = 0.0;
    int i;
    for (i = 0; i <= m; i++)
    {
        real ri = r * mw_exp(i * dl);
        mwvector x = atAngle(ri, thetaDeg);
        real beta = nbSidmBeta(law, -1.0 - 2.0 * ri / (rs + ri));
        real F;
        if (i > 0)
            lam += (prevBeta + beta) * dl;
        F = mw_exp(lam) * nbHaloDensity(pot, x) * inwardG(pot, x) * ri;
        if (i > 0)
            integral += 0.5 * dl * (prevF + F);
        prevBeta = beta;
        prevF = F;
    }
    return integral;
}

static real referenceSigma(const Potential* pot, SidmBeta law, real r, real thetaDeg)
{
    return mw_sqrt(jeansIntegral(pot, law, r, thetaDeg, 1.0e5, 40000)
                   / nbHaloDensity(pot, atAngle(r, thetaDeg)));
}

static real lookupSigmaR(const NBodySidmJeansGrid* g, mwvector x, real* sigmaT)
{
    real sr, st;
    nbSidmJeansLookup(g, x, &sr, &st);
    if (sigmaT)
        *sigmaT = st;
    return sr;
}

/* The grid at the context's default size (sidmJeansRmax, sidmJeansRows,
 * sidmJeansRays). */
static NBodySidmJeansGrid* defaultGrid(const Potential* pot, SidmBeta law, NBodyStatus* rc)
{
    return nbSidmJeansBuild(pot, law, defaultNBodyCtx.sidmJeansRmax, (int) defaultNBodyCtx.sidmJeansRows,
                            (int) defaultNBodyCtx.sidmJeansRays, 0.0, rc);
}

/* ---------------------------------------------------------------- jeans */
static void groupJeans(void)
{
    Potential mw = milkyWay(), nfw = nfwOnly();
    NBodyStatus rc;
    NBodySidmJeansGrid* gL = defaultGrid(&mw, SidmBetaLudlow, &rc);
    NBodySidmJeansGrid* gH = defaultGrid(&mw, SidmBetaHansenStadel, &rc);
    NBodySidmJeansGrid* gZ = defaultGrid(&mw, SidmBetaZero, &rc);
    NBodySidmJeansGrid* gN = defaultGrid(&nfw, SidmBetaZero, &rc);
    const int nr = 400;
    FILE* f;
    int i, j, n;
    real rs = mw.halo.scaleLength;

    /* Profiles: sigma_r at four angles, sigma_t in the plane, the other beta
     * laws, isothermal, NFW-only grid and closed form, beta laws, halo density. */
    f = openOut("jeans_profiles.txt");
    fprintf(f, "# r sr0 sr30 sr60 sr90 st90 srH90 stH90 srZ90 iso90 iso0 srN lokas betaL betaH rho_halo gamma (km/s, SMU/kpc^3)\n");
    for (i = 0; i < nr; i++)
    {
        real r = 0.1 * mw_pow(4000.0, (real) i / (nr - 1));
        real st90, stH, gamma = -1.0 - 2.0 * r / (rs + r);
        real sr0 = lookupSigmaR(gL, atAngle(r, 0.0), NULL);
        real sr30 = lookupSigmaR(gL, atAngle(r, 30.0), NULL);
        real sr60 = lookupSigmaR(gL, atAngle(r, 60.0), NULL);
        real sr90 = lookupSigmaR(gL, atAngle(r, 90.0), &st90);
        real srH = lookupSigmaR(gH, atAngle(r, 90.0), &stH);
        real srZ = lookupSigmaR(gZ, atAngle(r, 90.0), NULL);
        real iso90 = mw_sqrt(inwardG(&mw, atAngle(r, 90.0)) * r / 2.0);
        real iso0 = mw_sqrt(inwardG(&mw, atAngle(r, 0.0)) * r / 2.0);
        real srN = lookupSigmaR(gN, atAngle(r, 90.0), NULL);
        real lm = lokasMamonSigma(&nfw.halo, r);
        fprintf(f, "%.8g %.8g %.8g %.8g %.8g %.8g %.8g %.8g %.8g %.8g %.8g %.8g %.8g %.8g %.8g %.8g %.8g\n",
                r, sr0 * KMS, sr30 * KMS, sr60 * KMS, sr90 * KMS, st90 * KMS, srH * KMS, stH * KMS,
                srZ * KMS, iso90 * KMS, iso0 * KMS, srN * KMS, lm * KMS,
                nbSidmBeta(SidmBetaLudlow, gamma), nbSidmBeta(SidmBetaHansenStadel, gamma),
                nbHaloDensity(&mw, atAngle(r, 90.0)), gamma);
    }
    fclose(f);

    /* Meridional map of sigma_r (ludlow), R and z from 0 to 60 kpc. */
    f = openOut("jeans_map.txt");
    fprintf(f, "# R z sigma_r(km/s)\n");
    n = 241;
    for (i = 0; i < n; i++)
        for (j = 0; j < n; j++)
        {
            real R = 60.0 * i / (n - 1), z = 60.0 * j / (n - 1);
            if (R == 0.0 && z == 0.0)
                z = 1e-3;
            fprintf(f, "%.5g %.5g %.8g\n", R, z, lookupSigmaR(gL, vec3(R, 0.0, z), NULL) * KMS);
        }
    fclose(f);

    /* Grid error against the fine reference at three radial steps (3x, 1x and
     * 1/3x the default), on the pole and plane rays. */
    {
        const int nd = (int) defaultNBodyCtx.sidmJeansRows - 1;
        const int sizes[3] = { nd / 3 + 1, nd + 1, 3 * nd + 1 };
        NBodySidmJeansGrid* gs[3];
        int s;
        for (s = 0; s < 3; s++)
            gs[s] = nbSidmJeansBuildSized(&mw, SidmBetaLudlow, 0.0, sizes[s],
                                          (int) defaultNBodyCtx.sidmJeansRays, SIDM_JEANS_RMIN,
                                          defaultNBodyCtx.sidmJeansRmax, 0.0, &rc);
        f = openOut("jeans_error.txt");
        fprintf(f, "# r theta ref(km/s) err%d err%d err%d errNFWvsLokas K (columns 4-6: grids of that many rows; "
                   "K = -y'/I, so a row of step Delta errs by Delta^2 K / 24)\n", sizes[0], sizes[1], sizes[2]);
        for (j = 0; j < 2; j++)
        {
            real th = j == 0 ? 90.0 : 0.0;
            for (i = 0; i < 260; i++)
            {
                real r = 0.5 * mw_pow(300.0, (real) i / 259.0);   /* 0.5 to 150 kpc */
                real ref = referenceSigma(&mw, SidmBetaLudlow, r, th);
                real e[3];
                real lm = lokasMamonSigma(&nfw.halo, r);
                real eN = lookupSigmaR(gN, atAngle(r, th), NULL) / lm - 1.0;
                real K;
                for (s = 0; s < 3; s++)
                    e[s] = lookupSigmaR(gs[s], atAngle(r, th), NULL) / ref - 1.0;
                {
                    /* K = -y'/I with y = r e^lambda rho g in l = ln r and lambda = 0 at r:
                     * d ln y / dl = 1 + 2 beta + gamma + d ln g / d ln r. */
                    const real eps = 1.0e-4;
                    real gamma = -1.0 - 2.0 * r / (rs + r);
                    real beta = nbSidmBeta(SidmBetaLudlow, gamma);
                    real dlng = (mw_log(inwardG(&mw, atAngle(r * mw_exp(eps), th)))
                                 - mw_log(inwardG(&mw, atAngle(r * mw_exp(-eps), th)))) / (2.0 * eps);
                    real y = r * nbHaloDensity(&mw, atAngle(r, th)) * inwardG(&mw, atAngle(r, th));
                    real I = jeansIntegral(&mw, SidmBetaLudlow, r, th, 1.0e5, 40000);
                    K = -y * (1.0 + 2.0 * beta + gamma + dlng) / I;
                }
                fprintf(f, "%.8g %.1f %.8g %.6e %.6e %.6e %.6e %.6e\n", r, th, ref * KMS, e[0], e[1], e[2], eN, K);
            }
        }
        fclose(f);
        for (s = 0; s < 3; s++)
            nbSidmJeansFree(gs[s]);
    }

    /* Angle step: the lookup's error just above the disk plane at 15 kpc for
     * rays 3, 1 and 0.5 deg apart, all at the default rows. */
    {
        const int rays[3] = { 31, 91, 181 };
        const real r = 15.0;
        NBodySidmJeansGrid* ga[3];
        int s;
        for (s = 0; s < 3; s++)
            ga[s] = nbSidmJeansBuildSized(&mw, SidmBetaLudlow, 0.0, (int) defaultNBodyCtx.sidmJeansRows, rays[s],
                                          SIDM_JEANS_RMIN, defaultNBodyCtx.sidmJeansRmax, 0.0, &rc);
        f = openOut("jeans_angle.txt");
        fprintf(f, "# r = %g kpc; latitude(deg) ref(km/s) err%d err%d err%d (rays)\n", r, rays[0], rays[1], rays[2]);
        for (i = 0; i <= 200; i++)
        {
            real b = 0.04 * i;                                    /* 0 to 8 deg */
            real ref = referenceSigma(&mw, SidmBetaLudlow, r, 90.0 - b);
            fprintf(f, "%.4f %.8g", b, ref * KMS);
            for (s = 0; s < 3; s++)
                fprintf(f, " %.6e", lookupSigmaR(ga[s], atAngle(r, 90.0 - b), NULL) / ref - 1.0);
            fprintf(f, "\n");
        }
        fclose(f);
        for (s = 0; s < 3; s++)
            nbSidmJeansFree(ga[s]);
    }

    nbSidmJeansFree(gL);
    nbSidmJeansFree(gH);
    nbSidmJeansFree(gZ);
    nbSidmJeansFree(gN);
}

/* ---------------------------------------------------------------- halo */
static void groupHalo(void)
{
    Potential mw = milkyWay();
    NBodyStatus rc;
    NBodySidmJeansGrid* g = defaultGrid(&mw, SidmBetaLudlow, &rc);
    dsfmt_t prng;
    FILE* f;
    int i;
    mwvector pos = vec3(30.0, 0.0, 0.0);
    mwvector rhat = vec3(1.0, 0.0, 0.0), eth = vec3(0.0, 0.0, -1.0), eph = vec3(0.0, 1.0, 0.0);
    real sr, st;

    /* 1. Raw draws at R = 30 kpc in the disk plane with the grid's widths. */
    nbSidmJeansLookup(g, pos, &sr, &st);
    dsfmt_init_gen_rand(&prng, SEED);
    f = openOut("halo_draws.txt");
    fprintf(f, "# sigma_r %.8g sigma_t %.8g (kpc/Gyr) at R = 30 kpc; columns u_r u_theta u_phi\n", sr, st);
    for (i = 0; i < 300000; i++)
    {
        mwvector u = nbSidmDrawHaloVelocity(&prng, pos, sr, st);
        fprintf(f, "%.6g %.6g %.6g\n", mw_dotv(u, rhat), mw_dotv(u, eth), mw_dotv(u, eph));
    }
    fclose(f);

    /* 2. Which partners get chosen: a particle at rest, sigma = 1, a draw is
     * accepted with P = 1 - exp(-k |v - u|), the step's probability with one channel. */
    {
        const real k = 0.02;
        Body b = EMPTY_BODY;
        b.bodynode.type = BODY(TRUE);
        b.bodynode.mass = 1.0;
        f = openOut("halo_partners.txt");
        fprintf(f, "# accepted partner speed |u| and post-kick speed |v'| (sigma = 1, v = 0, k = %.3g)\n", k);
        for (i = 0; i < 4000000; i++)
        {
            mwvector u = nbSidmDrawHaloVelocity(&prng, pos, 1.0, 1.0);
            real w = mw_absv(u);
            if (mwXrandom(&prng, 0.0, 1.0) < 1.0 - mw_exp(-k * w))
            {
                Vel(&b) = vec3(0.0, 0.0, 0.0);
                nbSidmHaloKick(&b, &prng, u);
                fprintf(f, "%.6g %.6g\n", w, mw_absv(Vel(&b)));
            }
        }
        fclose(f);
    }

    /* 3. Mean energy change per halo kick as a function of the particle's
     * speed (sigma = 1, partners weighted by 1 - exp(-k |v - u|)). */
    {
        const real k = 0.02;
        Body b = EMPTY_BODY;
        int s;
        b.bodynode.type = BODY(TRUE);
        b.bodynode.mass = 1.0;
        f = openOut("halo_deltaE.txt");
        fprintf(f, "# speed mean_dE se_dE kicks (sigma = 1, m = 1, k = %.3g)\n", k);
        for (s = 0; s <= 24; s++)
        {
            real v = 0.25 * s;
            double sum = 0.0, sum2 = 0.0;
            long n = 0;
            for (i = 0; i < 3000000; i++)
            {
                mwvector u = nbSidmDrawHaloVelocity(&prng, pos, 1.0, 1.0);
                mwvector v0 = vec3(v, 0.0, 0.0);
                if (mwXrandom(&prng, 0.0, 1.0) < 1.0 - mw_exp(-k * mw_distv(v0, u)))
                {
                    real dE;
                    Vel(&b) = v0;
                    dE = nbSidmHaloKick(&b, &prng, u);
                    sum += dE;
                    sum2 += dE * dE;
                    n++;
                }
            }
            {
                double mean = sum / n, se = sqrt((sum2 / n - mean * mean) / n);
                fprintf(f, "%.4f %.8g %.8g %ld\n", v, mean, se, n);
            }
        }
        fclose(f);
    }
    nbSidmJeansFree(g);
}

/* ---------------------------------------------------------------- thermal */
/* An ensemble of particles that only feels the halo channel of an isotropic
 * halo (sigma = 1). Each step: draw u, accept with P = 1 - exp(-k |v - u|),
 * kick. Variant 0 is the code; 1 kicks with a second, fresh draw; 2 accepts
 * with a fixed probability, ignoring |v - u|. */
static void groupThermal(void)
{
    const int M = 20000, T = 3000, every = 10;
    const real k = 0.02;
    const real p0 = 1.0 - exp(-k * 4.0 / sqrt(M_PI)); /* the code's mean rate at equilibrium */
    mwvector pos = vec3(30.0, 0.0, 0.0);
    int variant, start;
    FILE* fm = openOut("thermal_mean.txt");
    FILE* fs = openOut("thermal_speeds.txt");
    fprintf(fm, "# variant start step mean_v2 mean_kicks\n");
    fprintf(fs, "# variant start speed (final step)\n");

    for (variant = 0; variant < 3; variant++)
        for (start = 0; start < 2; start++)
        {
            Body* b = (Body*) mwCallocA((size_t) M, sizeof(Body));
            dsfmt_t prng;
            long kicks = 0;
            int i, t;
            dsfmt_init_gen_rand(&prng, SEED + 10 * variant + start);
            for (i = 0; i < M; i++)
            {
                Body e = EMPTY_BODY;
                e.bodynode.type = BODY(TRUE);
                e.bodynode.mass = 1.0;
                b[i] = e;
                Pos(&b[i]) = pos;
                Vel(&b[i]) = start == 0 ? vec3(0.0, 0.0, 0.0) : vec3(4.0, 0.0, 0.0);
            }
            for (t = 0; t <= T; t++)
            {
                if (t % every == 0)
                {
                    double s2 = 0.0;
                    for (i = 0; i < M; i++)
                        s2 += mw_sqrv(Vel(&b[i]));
                    fprintf(fm, "%d %d %d %.8g %.6g\n", variant, start, t, s2 / M, (double) kicks / M);
                }
                if (t == T)
                    break;
                for (i = 0; i < M; i++)
                {
                    mwvector u = nbSidmDrawHaloVelocity(&prng, pos, 1.0, 1.0);
                    real P = variant == 2 ? p0 : 1.0 - mw_exp(-k * mw_distv(Vel(&b[i]), u));
                    if (mwXrandom(&prng, 0.0, 1.0) < P)
                    {
                        if (variant == 1)
                            u = nbSidmDrawHaloVelocity(&prng, pos, 1.0, 1.0);
                        nbSidmHaloKick(&b[i], &prng, u);
                        kicks++;
                    }
                }
            }
            for (i = 0; i < M; i++)
                fprintf(fs, "%d %d %.6g\n", variant, start, mw_absv(Vel(&b[i])));
            mwFreeA(b);
        }
    fclose(fm);
    fclose(fs);
}

/* ---------------------------------------------------------------- box */
static NBodyCtx baseCtx(void)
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

static Body* darkBodies(int n)
{
    Body* bodies = (Body*) mwCallocA((size_t) n, sizeof(Body));
    int i;
    for (i = 0; i < n; i++)
    {
        Body b = EMPTY_BODY;
        b.bodynode.type = BODY(TRUE);
        b.bodynode.id = i + 1;
        b.bodynode.mass = 1.0;
        bodies[i] = b;
    }
    return bodies;
}

/* Same measurement as sidm_test's uniform box, for any k, and with the
 * interaction radius set as a multiple of the k-th neighbor distance:
 * hFactor > 1 gives full lists (sphere to the k-th neighbor, corrected),
 * hFactor < 1 gives short lists (fixed sphere of radius h, not corrected). */
static void boxRate(FILE* f, int k, real hFactor)
{
    const int n = 20000, steps = 200;
    const real sigma = 1.0, target = 0.01;
    NBodyCtx ctx = baseCtx();
    NBodyState st = EMPTY_NBODYSTATE;
    real rk = mw_cbrt(3.0 * k / (4.0 * M_PI * (real) n));
    real h = hFactor * rk;
    real R = mw_fmin(rk, h);              /* sphere radius the search ends at */
    real margin = 2.5 * R, outer = margin - 1.5 * R;
    int* inside = (int*) mwCallocA((size_t) n, sizeof(int));
    int nInside = 0, nNear = 0, i, s;
    long flags = 0, foundSum = 0, fullCount = 0, turns = 0;
    real vsum2 = 0.0, rhoLocal, meanRel, rate;
    dsfmt_t prng;
    Body* bodies = darkBodies(n);

    dsfmt_init_gen_rand(&prng, SEED + 2);
    for (i = 0; i < n; i++)
    {
        Pos(&bodies[i]) = vec3(mwXrandom(&prng, 0.0, 1.0), mwXrandom(&prng, 0.0, 1.0), mwXrandom(&prng, 0.0, 1.0));
        Vel(&bodies[i]) = vec3(sigma * gaussian(&prng), sigma * gaussian(&prng), sigma * gaussian(&prng));
    }
    ctx.sidmNeighbors = (unsigned int) k;
    ctx.sidmRadius = h;
    ctx.sidmCrossSection = target / ((real) n * 4.0 * sigma / mw_sqrt(M_PI) * ctx.timestep);
    setInitialNBodyState(&st, &ctx, bodies, n);
    for (i = 0; i < n; i++)
    {
        mwvector x = Pos(&st.bodytab[i]);
        inside[i] = X(x) > margin && X(x) < 1.0 - margin && Y(x) > margin && Y(x) < 1.0 - margin
                 && Z(x) > margin && Z(x) < 1.0 - margin;
        nInside += inside[i];
        nNear += X(x) > outer && X(x) < 1.0 - outer && Y(x) > outer && Y(x) < 1.0 - outer
              && Z(x) > outer && Z(x) < 1.0 - outer;
        vsum2 += mw_sqrv(Vel(&st.bodytab[i]));
    }
    rhoLocal = (real) nNear / cube(1.0 - 2.0 * outer);
    meanRel = 4.0 * mw_sqrt(vsum2 / (3.0 * n)) / mw_sqrt(M_PI);
    rate = ctx.sidmCrossSection * rhoLocal * meanRel * ctx.timestep;
    for (s = 0; s < steps; s++)
    {
        if (nbStatusIsFatal(nbSidmNeighbors(&ctx, &st)))
        {
            fprintf(stderr, "box step failed\n");
            exit(1);
        }
        for (i = 0; i < n; i++)
        {
            if (!inside[i])
                continue;
            flags += st.sidmScattered[i] != 0;
            if (st.sidmNeighborCount[i] >= 0)
            {
                turns++;
                foundSum += st.sidmNeighborCount[i];
                fullCount += st.sidmNeighborCount[i] == k;
            }
        }
    }
    {
        real measured = (real) flags / ((real) nInside * steps) / rate;
        real se = mw_sqrt((real) flags) / ((real) nInside * steps) / rate;
        fprintf(f, "%d %.3f %d %ld %.6f %.6f %.4f %.4f\n", k, hFactor, nInside, flags, measured, se,
                (double) foundSum / turns, (double) fullCount / turns);
        fflush(f);
        printf("box k=%d h/r_k=%.2f: rate %.4f +- %.4f, <found> %.2f, full %.3f\n", k, hFactor, measured, se,
               (double) foundSum / turns, (double) fullCount / turns);
    }
    mwFreeA(inside);
    destroyNBodyState(&st);
}

static void groupBox(void)
{
    const int ks[] = { 4, 8, 16, 32, 64, 128 };
    size_t i;
    FILE* f = openOut("box_rate.txt");
    fprintf(f, "# k h_over_rk interior scatters rate_over_exact se mean_found frac_full\n");
    for (i = 0; i < sizeof(ks) / sizeof(ks[0]); i++)
        boxRate(f, ks[i], 3.0);           /* full lists */
    boxRate(f, 32, 0.5);                  /* short lists, fixed sphere */
    boxRate(f, 32, 0.8);
    boxRate(f, 64, 0.6);
    fclose(f);
}

/* ---------------------------------------------------------------- pair */
/* Two dark particles of unequal mass, no potential, scatter through the real
 * SIDM step. Momentum and energy must not change; the scattering angle must be
 * isotropic in the center-of-mass frame. */
static void groupPair(void)
{
    NBodyCtx ctx = baseCtx();
    NBodyState st = EMPTY_NBODYSTATE;
    Body* b = darkBodies(2);
    dsfmt_t prng;
    FILE* f = openOut("pair_angles.txt");
    FILE* fs = openOut("pair_summary.txt");
    int t, scatters = 0;
    real maxDP = 0.0, maxDE = 0.0;
    mwvector p0;
    real E0;

    dsfmt_init_gen_rand(&prng, SEED + 3);
    b[0].bodynode.mass = 1.0;
    b[1].bodynode.mass = 3.0;
    Pos(&b[0]) = vec3(0.0, 0.0, 0.0);
    Pos(&b[1]) = vec3(0.01, 0.0, 0.0);
    Vel(&b[0]) = vec3(3.0, -1.0, 2.0);
    Vel(&b[1]) = vec3(-1.0, 0.5, 0.0);
    ctx.sidmNeighbors = 1;
    ctx.sidmRadius = 1.0;
    /* p = 1/2 kappa m_j / V |dv| dt, V = 4/3 pi 0.01^3; aim for p ~ 0.3 */
    ctx.sidmCrossSection = 0.3 / (0.5 * 3.0 / (4.0 / 3.0 * M_PI * cube(0.01)) * 4.6 * ctx.timestep);
    setInitialNBodyState(&st, &ctx, b, 2);
    p0 = mw_addv(mw_mulvs(Vel(&st.bodytab[0]), 1.0), mw_mulvs(Vel(&st.bodytab[1]), 3.0));
    E0 = 0.5 * 1.0 * mw_sqrv(Vel(&st.bodytab[0])) + 0.5 * 3.0 * mw_sqrv(Vel(&st.bodytab[1]));
    fprintf(f, "# cos(angle between relative velocity before and after) per pair scatter\n");
    for (t = 0; t < 200000; t++)
    {
        mwvector rel0 = mw_subv(Vel(&st.bodytab[0]), Vel(&st.bodytab[1]));
        mwvector p, rel1;
        real E;
        nbSidmNeighbors(&ctx, &st);
        if (st.sidmScattered[0] == 1)
        {
            scatters++;
            rel1 = mw_subv(Vel(&st.bodytab[0]), Vel(&st.bodytab[1]));
            fprintf(f, "%.8f\n", mw_dotv(rel0, rel1) / (mw_absv(rel0) * mw_absv(rel1)));
        }
        p = mw_addv(mw_mulvs(Vel(&st.bodytab[0]), 1.0), mw_mulvs(Vel(&st.bodytab[1]), 3.0));
        E = 0.5 * 1.0 * mw_sqrv(Vel(&st.bodytab[0])) + 0.5 * 3.0 * mw_sqrv(Vel(&st.bodytab[1]));
        maxDP = mw_fmax(maxDP, mw_absv(mw_subv(p, p0)) / mw_absv(p0));
        maxDE = mw_fmax(maxDE, mw_abs(E / E0 - 1.0));
    }
    fprintf(fs, "steps 200000\nscatters %d\nmax_rel_momentum_change %.3e\nmax_rel_energy_change %.3e\n",
            scatters, maxDP, maxDE);
    fclose(f);
    fclose(fs);
    destroyNBodyState(&st);
}

/* ---------------------------------------------------------------- halorate */
/* Isolated dark particles in the Milky Way potential (no neighbors within the
 * interaction radius), each with the local circular speed on a tangential
 * orbit. The SIDM step runs many times with the velocities reset each step;
 * halo scatters per particle-step are compared with kappa rho <|v - u|> dt,
 * where the mean over u uses the same draw function with its own generator. */
static void groupHaloRate(void)
{
    const int n = 3000, steps = 10000;
    NBodyCtx ctx = baseCtx();
    NBodyState st = EMPTY_NBODYSTATE;
    Body* b = darkBodies(n);
    Potential mw = milkyWay();
    NBodyStatus rc;
    NBodySidmJeansGrid* g = defaultGrid(&mw, SidmBetaLudlow, &rc);
    mwvector* v0 = (mwvector*) mwMallocA(n * sizeof(mwvector));
    real* expect = (real*) mwMallocA(n * sizeof(real));
    long* hits = (long*) mwCallocA(n, sizeof(long));
    double* dEsum = (double*) mwCallocA(n, sizeof(double));
    dsfmt_t prng;
    FILE* f;
    int i, s, j;

    ctx.potentialType = EXTERNAL_POTENTIAL_DEFAULT;
    ctx.pot = mw;
    ctx.sidmDispersion = SidmDispersionJeans;
    ctx.sidmBeta = SidmBetaLudlow;
    ctx.sidmRadius = 1.0e-6;     /* no neighbors: halo channel only */
    ctx.sidmCrossSection = 50.0 * NBODY_CM2_PER_G_TO_KPC2_PER_SMU;
    ctx.timestep = 2.0e-3;
    dsfmt_init_gen_rand(&prng, SEED + 4);
    for (i = 0; i < n; i++)
    {
        real r = 3.0 * mw_pow(100.0, (real) i / (n - 1));    /* 3 to 300 kpc */
        real ct = mwXrandom(&prng, -1.0, 1.0), ph = mwXrandom(&prng, 0.0, 2.0 * M_PI);
        real stt = mw_sqrt(1.0 - ct * ct);
        mwvector x = vec3(r * stt * mw_cos(ph), r * stt * mw_sin(ph), r * ct);
        mwvector zhat = vec3(0.0, 0.0, 1.0);
        mwvector tang = mw_crossv(zhat, x);
        real vc = mw_sqrt(inwardG(&mw, x) * r);
        if (mw_absv(tang) < 1e-9 * r)
            tang = vec3(1.0, 0.0, 0.0);
        tang = mw_mulvs(tang, 1.0 / mw_absv(tang));
        Pos(&b[i]) = x;
        v0[i] = mw_mulvs(tang, vc);
        Vel(&b[i]) = v0[i];
    }
    setInitialNBodyState(&st, &ctx, b, n);
    /* Expected probability per step for each particle. */
    {
        dsfmt_t q;
        dsfmt_init_gen_rand(&q, SEED + 5);
        for (i = 0; i < n; i++)
        {
            real sr, stt, sum = 0.0;
            mwvector x = Pos(&st.bodytab[i]);
            nbSidmJeansLookup(g, x, &sr, &stt);
            for (j = 0; j < 4000; j++)
                sum += 1.0 - mw_exp(-ctx.sidmCrossSection * nbHaloDensity(&mw, x)
                                    * mw_distv(v0[i], nbSidmDrawHaloVelocity(&q, x, sr, stt)) * ctx.timestep);
            expect[i] = sum / 4000;
        }
    }
    for (s = 0; s < steps; s++)
    {
        for (i = 0; i < n; i++)
            Vel(&st.bodytab[i]) = v0[i];
        nbSidmNeighbors(&ctx, &st);
        for (i = 0; i < n; i++)
            if (st.sidmScattered[i] == 2)
            {
                hits[i]++;
                dEsum[i] += st.sidmHaloDeltaE[i];
            }
    }
    f = openOut("halo_rate.txt");
    fprintf(f, "# r v_circ(kpc/Gyr) sigma_r sigma_t rho_halo expected_P hits steps dE_sum (dt = %.4g, kappa = %.6g)\n",
            ctx.timestep, ctx.sidmCrossSection);
    for (i = 0; i < n; i++)
    {
        real sr, stt;
        mwvector x = Pos(&st.bodytab[i]);
        nbSidmJeansLookup(g, x, &sr, &stt);
        fprintf(f, "%.6g %.6g %.6g %.6g %.6g %.6e %ld %d %.6e\n", mw_absv(x), mw_absv(v0[i]), sr, stt,
                nbHaloDensity(&mw, x), expect[i], hits[i], steps, dEsum[i]);
    }
    fclose(f);
    destroyNBodyState(&st);
    nbSidmJeansFree(g);
    mwFreeA(v0);
    mwFreeA(expect);
    mwFreeA(hits);
    mwFreeA(dEsum);
}

int main(int argc, char** argv)
{
    int i;
    if (argc < 2)
    {
        fprintf(stderr, "usage: %s OUTDIR [jeans halo thermal box pair halorate]\n", argv[0]);
        return 1;
    }
    outDir = argv[1];
    for (i = 2; i < argc || argc == 2; i++)
    {
        const char* g = argc == 2 ? "all" : argv[i];
        int all = strcmp(g, "all") == 0;
        if (all || !strcmp(g, "jeans")) groupJeans();
        if (all || !strcmp(g, "halo")) groupHalo();
        if (all || !strcmp(g, "thermal")) groupThermal();
        if (all || !strcmp(g, "box")) groupBox();
        if (all || !strcmp(g, "pair")) groupPair();
        if (all || !strcmp(g, "halorate")) groupHaloRate();
        if (argc == 2)
            break;
    }
    return 0;
}
