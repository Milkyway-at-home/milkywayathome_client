-- /* Copyright (c) 2016-2018 Siddhartha Shelton */

-- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- 
-- DEAR LUA USER:
-- This is the developer version of the lua parameter file. 
-- It gives all the options you can have. 
-- Many of these the client will not need.

-- NOTE --
-- to fully utilize this lua, need to compile with -DNBODY_DEV_OPTIONS=ON
-- if you are using single component plummer model, it will take the baryonic
-- matter component parameters. meaning you input should look like
-- ft, time_ratio, rscale_baryon, radius_ratio, baryon mass, mass ratio
-- typical parameters: 4.0, 1.0, 0.2, 0.2, 12, 0.2 (52.5, 28.6, -156, 79, 107)
-- 222288.47 solar masses = 1 Structure Mass Unit (SMU)

-- available option: using a user inputted list of bodies. Sent in as an 
-- optional arguement after dwarf parameter list
-- MUST still include dwarf parameter list
-- can control what model to use below
-- simulation time still taken as the first parameter in the list

-- IMPORTANT -- IMPORTANT -- IMPORTANT -- IMPORTANT -- IMPORTANT -- 
-- Structural changes to this file also need to be changed in the 
-- lua files in the tests directory (nbody/tests/mixeddwarf_models/) and (nbody/tests/orphan_models/)
-- especially if the changes are not backwards compatible with the previous format
-- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- --

-- -- -- -- -- -- -- -- -- DWARF STARTING LOCATION   -- -- -- -- -- -- -- --
-- these only get used if only 6 parameters are input from shell script
-- otherwise they get reset later with the inputs (if 11 given)
preset_orbit_parameter_l  = 258     -- deg
preset_orbit_parameter_b  = 45.8    -- deg
preset_orbit_parameter_r  = 21.5    -- kpc
preset_orbit_parameter_vx = -185.5  -- kpc/Gyr
preset_orbit_parameter_vy = 54.7    -- kpc/Gyr
preset_orbit_parameter_vz = 147.4   -- kpc/Gyr
-- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- 

-- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- 
-- -- -- -- -- -- -- -- -- MODEL SETTINGS -- -- -- -- -- -- -- -- -- -- -- --
-- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- 
-- --       ModelComponent Options:    -- -- -- -- -- -- -- -- -- -- -- -- -- 
-- --       2 - TWO COMPONENT MODEL    -- -- -- -- -- -- -- -- -- -- -- -- --
-- --       1 - SINGLE COMPONENT MODEL  -- -- -- - -- -- -- -- -- -- -- -- -- 
-- --       0 - NO DWARF MODEL         -- -- -- -- -- -- -- -- -- -- -- -- --
ModelComponents   = 2         -- -- TWO COMPONENTS SWITCH   -- -- -- -- -- --
manual_bodies     = false     -- -- USE THE MANUAL BODY LIST   -- -- -- -- --
-- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- --

        
-- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- --
-- -- -- -- -- -- -- -- -- STANDARD  SETTINGS   -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- --      
-- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- --
totalBodies           = 50000       -- -- NUMBER OF TOTAL BODIES                                               -- --
totalLightBodies      = 0       -- -- NUMBER OF LIGHT MATTER BODIES                                        -- --

nbodyLikelihoodMethod = "EMD"       -- -- HIST COMPARE METHOD                                                  -- --
nbodyMinVersion       = "1.96"      -- -- MINIMUM APP VERSION                                                  -- --

run_null_potential    = true       -- -- NULL POTENTIAL SWITCH                                                -- --
use_tree_code         = true        -- -- USE TREE CODE NOT EXACT                                              -- --
print_reverse_orbit   = false       -- -- PRINT REVERSE ORBIT SWITCH (WORKS FOR LMC_body = false)              -- --
print_out_parameters  = false       -- -- PRINT OUT ALL PARAMETERS                                             -- --

LMC_body              = false        -- -- PRESENCE OF LMC (TURN OFF FOR NULL POTENTIAL)                        -- --
LMC_function          = 1           -- -- 1: Plummer 2: Henrquist 3: Hernquist with cutoff                     -- --
LMC_scaleRadius       = 15          -- --  kpc                                                                 -- --
LMC_cutoff            = 16          -- --  kpc  This is used only for Hernquist with cutoff                    -- --
preset_LMC_Mass       = 449865.888  -- -- SMU (used unless specified in arguments)                             -- --
LMC_DynamicalFriction = true    -- -- LMC DYNAMICAL FRICTION SWITCH (IGNORED IF NO LMC)                        -- --
CoulombLogarithm      = 15      -- -- ln(r/1.22*CoulombLogarithm) (Patel et al. 2020) COULOMB LOGARITHM USED   -- --
                                -- -- IN DYNAMICAL FRICTION CALCULATION                                        -- --

SunGCDist             = 8.0       -- -- Distance between Sun and Galactic Center                               -- --
SunVelx               = 10.3      -- -- Sun's x-velocity (kpc/Gyr) (Hogg et al. (2005))                        -- --
SunVely               = 229.2     -- -- Sun's y-velocity (kpc/Gyr)                                             -- --
SunVelz               = 6.9       -- -- Sun's z-velocity (kpc/Gyr)                                             -- --

UseOldSofteningLength = 0         -- -- Uses old softening length formula from v1.76 and eariler               -- --
-- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- --


-- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- --
-- -- -- -- -- -- -- -- --  SIDM SETTINGS -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- --      
-- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- --
UseSIDM = true                      -- -- Include self-interacting dark matter scattering                      -- --
SIDM_neighbors = 32                 -- -- Number of nearest neighbors to check for scattering                  -- --
SIDM_interaction_radius = 0.1       -- -- Maximum distance (kpc) for neighbor search                           -- --
SIDM_cross_section = 1.0            -- -- SIDM scattering cross section (cm^2/g)                               -- --
SIDM_dispersion = "jeans"           -- -- Halo velocity dispersion: "jeans", "isothermal" or "constant"        -- --
SIDM_beta = "ludlow"                -- -- Anisotropy for "jeans": "ludlow", "hansen-stadel" or "zero"          -- --
SIDM_vel_disp = 0.0                 -- -- Halo dispersion for "constant" only (kpc/Gyr), must be > 0           -- --
SIDM_jeans_rmax = 150.0             -- -- "jeans" only: Jeans grid max radius (kpc)                            -- --
SIDM_jeans_rows = 526               -- -- "jeans" only: Number of radius grid points from 0.1 kpc to rmax      -- --
SIDM_jeans_rays = 91                -- -- "jeans" only: Number of angles from pole to disk plane               -- --
-- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- --

arg = { ... } -- -- TAKING USER INPUT
assert((#arg == 6 or #arg == 7 or #arg == 8 or #arg == 11 or #arg == 12 or #arg == 13), "Expects either 6, 7, 8, 11, 12, or 13 arguments")
assert(argSeed ~= nil, "Expected seed") -- STILL EXPECTING SEED AS INPUT FOR THE FUTURE
argSeed = 34086709 -- -- SETTING SEED TO FIXED VALUE
--argSeed = 34086710 -- -- SETTING SEED TO FIXED VALUE
prng = DSFMT.create(argSeed)
-- -- -- -- -- -- -- -- -- ROUNDING USER INPUT -- -- -- -- -- -- -- --
function round(num, places)
  local mult = 10.0^(places)
  return floor(num * mult + 0.5) / mult
end

-- -- -- -- -- -- ROUNDING TO AVOID DIFFERENT COMPUTER TERMINAL PRECISION -- -- -- -- -- --
dec = 9.0
evolveTime       = round( tonumber(arg[1]), dec )    -- Forward Time (Gyrs)
time_ratio       = round( tonumber(arg[2]), dec )    -- Forward Time / Backward Time
rscale_l         = round( tonumber(arg[3]), dec )    -- Baryonic Radius (kpc)
light_r_ratio    = round( tonumber(arg[4]), dec )    -- Baryonic Radius / (Baryonic Radius + Dark Matter Radius)
mass_l           = round( tonumber(arg[5]), dec )    -- Baryonic Mass (Structure Mass Units)
light_mass_ratio = round( tonumber(arg[6]), dec )    -- Baryonic Mass / (Baryonic Mass + Dark Matter Mass)
if (#arg == 7) then
    if manual_bodies then
        manual_body_file = arg[7]
        LMC_Mass = preset_LMC_Mass
    else 
        LMC_Mass = round( tonumber(arg[7]), dec )
    end
    orbit_parameter_l   = preset_orbit_parameter_l
    orbit_parameter_b   = preset_orbit_parameter_b
    orbit_parameter_r   = preset_orbit_parameter_r
    orbit_parameter_vx  = preset_orbit_parameter_vx
    orbit_parameter_vy  = preset_orbit_parameter_vy
    orbit_parameter_vz  = preset_orbit_parameter_vz
elseif (#arg == 8) then
    LMC_Mass = round( tonumber(arg[7]), dec )
    manual_body_file = arg[8]
    orbit_parameter_l   = preset_orbit_parameter_l
    orbit_parameter_b   = preset_orbit_parameter_b
    orbit_parameter_r   = preset_orbit_parameter_r
    orbit_parameter_vx  = preset_orbit_parameter_vx
    orbit_parameter_vy  = preset_orbit_parameter_vy
    orbit_parameter_vz  = preset_orbit_parameter_vz
elseif (#arg == 11) then
    orbit_parameter_l   = preset_orbit_parameter_l
    orbit_parameter_b   = round( tonumber(arg[7]), dec )
    orbit_parameter_r   = round( tonumber(arg[8]), dec )
    orbit_parameter_vx  = round( tonumber(arg[9]), dec )
    orbit_parameter_vy  = round( tonumber(arg[10]), dec )
    orbit_parameter_vz  = round( tonumber(arg[11]), dec )
    LMC_Mass = preset_LMC_Mass
elseif (#arg == 12) then
    orbit_parameter_l   = preset_orbit_parameter_l
    orbit_parameter_b   = round( tonumber(arg[7]), dec )
    orbit_parameter_r   = round( tonumber(arg[8]), dec )
    orbit_parameter_vx  = round( tonumber(arg[9]), dec )
    orbit_parameter_vy  = round( tonumber(arg[10]), dec )
    orbit_parameter_vz  = round( tonumber(arg[11]), dec )
    if manual_bodies then
        manual_body_file = arg[12]
        LMC_Mass = preset_LMC_Mass
    else
        LMC_Mass = round( tonumber(arg[12]), dec )
    end
elseif (#arg == 13) then
    orbit_parameter_l   = preset_orbit_parameter_l
    orbit_parameter_b   = round( tonumber(arg[7]), dec )
    orbit_parameter_r   = round( tonumber(arg[8]), dec )
    orbit_parameter_vx  = round( tonumber(arg[9]), dec )
    orbit_parameter_vy  = round( tonumber(arg[10]), dec )
    orbit_parameter_vz  = round( tonumber(arg[11]), dec )
    LMC_Mass = round( tonumber(arg[12]), dec )
    manual_body_file = arg[13]
else
    -- fallback to preset orbit parameters and LMC mass if not enough args
    orbit_parameter_l   = preset_orbit_parameter_l
    orbit_parameter_b   = preset_orbit_parameter_b
    orbit_parameter_r   = preset_orbit_parameter_r
    orbit_parameter_vx  = preset_orbit_parameter_vx
    orbit_parameter_vy  = preset_orbit_parameter_vy
    orbit_parameter_vz  = preset_orbit_parameter_vz
    LMC_Mass = preset_LMC_Mass
end 

if(ModelComponents == 1) then
   dwarfMass = mass_l
   rscale_t  = rscale_l
   rscale_d  = 1.0
   mass_d    = 0.0
else
   dwarfMass = mass_l / light_mass_ratio
   rscale_t  = rscale_l / light_r_ratio
   rscale_d  = rscale_t *  (1.0 - light_r_ratio)
   mass_d    = dwarfMass * (1.0 - light_mass_ratio)
end

--component 1 and 2 for 2 component model. comp 1 should always be updated even for 1 component, as it is used to 
--calculate dwarf-based softening length
comp1 = Dwarf.plummer{mass = mass_l, scaleLength = rscale_l} -- Dwarf Options: plummer, nfw, general_hernquist, cored, king, einasto
comp2 = Dwarf.nfw{mass = mass_d, scaleLength = rscale_d, rcut = 10.0} -- Dwarf Options: plummer, nfw, general_hernquist, cored, king, einasto



-- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- 
-- -- -- -- -- -- -- -- -- PARAMETER SETTINGS   -- -- -- -- -- -- -- -- -- --
-- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- --

-- -- -- -- -- -- -- --  OUTPUT SETTINGS  -- -- -- -- -- -- -- -- -- -- -- --
generateSimpleOutput = true       -- Simple output file includes: x, y, z, vx, vy, vz, mass
-- Full output file includes: x, y, z, l, b, r, vx, vy, vz, mass, vlos, pmra, pmdec, [lambda, beta]
-- NOTE: Lambda and Beta are optional and will only be included if the histogram parameters are set in makeHistogram()

-- -- -- -- -- -- -- -- -- HISTOGRAM   -- -- -- -- -- -- -- -- -- -- -- -- --

lda_bins        = 50      -- number of bins in lamdba direction
lda_lower_range = -150    -- lower range for lambda
lda_upper_range = 150     -- upepr range for lamdba

bta_bins        = 1       -- number of beta bins. normally use 1 for 1D hist
bta_lower_range = -15     -- lower range for beta
bta_upper_range = 15      -- upper range for beta

SigmaCutoff          = 2.5     -- -- sigma cutoff for outlier rejection DO NOT CHANGE -- --
SigmaIter            = 6       -- -- number of times to apply outlier rejection DO NOT CHANGE -- --
Correction           = 1.111   -- -- correction for outlier rejection   DO NOT CHANGE -- --
-- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- 

-- -- -- -- -- -- -- -- -- AlGORITHM OPTIONS -- -- -- -- -- -- -- --
use_best_likelihood  = false    -- use the best likelihood return code (ONLY SET TO TRUE FOR RUN-COMPARE)
best_like_start      = 0.98    -- what percent of sim to start

use_beta_disps       = true    -- use beta dispersions in likelihood
use_vel_disps        = false    -- use velocity dispersions in likelihood

-- if one of these is true, will get output for all 3 of the new histograms
-- if not computing likelihood scores, still need one of these to be true if want them computed/output
use_beta_comp        = true  -- calculate average beta, use in likelihood
use_vlos_comp        = true  -- calculate average los velocity, use in likelihood
use_avg_dist         = true  -- calculate average distance, use in likelihood
use_pm_comp          = true  -- calculate proper motion, use in likelihood

-- if using momentum likelihood, include momentum information in the parameters of the input
-- histogram (after <histogram> )with the following lines:
    -- L = {Lx, Ly, Lz} (angular momentum vector)
    -- LErr = {Err_Lx, Err_Ly, Err_Lz} (uncertainty in angular momentum vector)
-- These are in units of kpc^2/Gyr (no mass included)
use_momentum         = true  -- calculate angular momentum, use in likelihood

-- number of additional forward evolutions to do to calibrate the rotation of the bar
-- numCalibrationRuns + 1 additional forward evolutions will be done
-- if no bar potential is being used, this variable will be ignored
numCalibrationRuns = 0
-- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- --

-- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- --
-- -- -- -- -- -- -- -- -- ADVANCED DEVELOPER OPTIONS -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- --
-- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- --
-- -- -- -- -- -- These options only work if you compile nbody with  -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- --
-- -- -- -- -- -- the -DNBODY_DEV_OPTIONS set to on -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- - -- -- -- -- -- -- --  

useMultiOutputs       = true       -- -- WRITE MULTIPLE OUTPUTS                                                           -- --
freqOfOutputs         = 100         -- -- FREQUENCY OF WRITING OUTPUTS                                                     -- --

timestep_control      = false       -- -- control number of steps                                                          -- --
Ntime_steps           = 3000        -- -- number of timesteps to run                                                       -- --

use_max_soft_par      = false       -- -- limit the softening parameter value to a max value                               -- --
max_soft_par          = 0.8         -- -- kpc, if switch above is turned on, use this as the max softening parameter       -- --

generateInitialOutput = true       -- -- save initial dwarf galaxy state to initial.out before evolution                  -- --
-- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- --

-- -- -- -- -- -- -- -- --  Manual Sampling Bounds -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- --
-- If set to 0.0, will use default profile specific radial sampling bounds from nbody_mixeddwarf.c    -- -- 
-- NOTE: Only works when using mixeddwarf (not single component models)                               -- -- 

bound1 = 0.0         -- -- kpc, radial sampling bound for component 1                                 -- --
bound2 = 0.0         -- -- kpc, radial sampling bound for component 2                                 -- -- 
-- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- --
        
        
-- -- -- -- -- -- -- -- -- CHECK TIMESTEPS -- -- -- -- -- -- -- -- 
TooManyTimesteps = 0
        
function makePotential()
   if(run_null_potential == true) then
       print("running in null potential")
       return nil
   else
        --NOTE: To exclude a component from the potential, set component to "<component_name>.none" and include only an arbitrary "mass" argument
        return  Potential.create{
            spherical = Spherical.hernquist{ mass  = 20243.9650, scale = 0.442 },
            disk      = Disk.miyamotoNagai{ mass = 305908.804, scaleLength = 3.0, scaleHeight = 0.28 },
            disk2     = Disk.none{ mass = 0.0 },
            halo      = Halo.nfwmass{ scaleLength = 16.0, mass = 1.96591393e6 }
        }
   end
end

function get_timestep()
    if(timestep_control) then
        t = (evolveTime) / (Ntime_steps)
    elseif(ModelComponents == 2) then
        t = calculateTimestepMixedDwarf(comp1, comp2)
    else 
        t = sqr(1.0 / 10.0) * sqrt((pi_4_3 * cube(rscale_l)) / (mass_l))
    end

    if ((evolveTime/t > 150000 or t ~= t) and not timestep_control) then
        -- We could throw an error here, but instead let it run fast and return a poor likelihood
        -- This way users won't see errors in their workunit logs
        TooManyTimesteps = 1
        t = evolveTime/4.0
    end

    return t
end


function get_soft_par()
    --softening parameter only calculated based on dwarf,
    --so if manual bodies is turned on the calculated s.p. may be too large
    if (UseOldSofteningLength == 1) then
        sp_l, sp_cross, sp_d = calculateEps2(totalBodies, rscale_l, rscale_d, mass_l, mass_d)
    else
        sp_l, sp_cross, sp_d = calculateEps2Dwarf(comp1, comp2, totalLightBodies, totalBodies)
    end
    if ((manual_bodies or use_max_soft_par) and (sp_cross > max_soft_par^2)) then --dealing with softening parameter squared
        print("Using maximum softening parameter value of " .. tostring(max_soft_par) .. " kpc")
        return max_soft_par^2
    else
        return {sp_l, sp_cross, sp_d}
    end
end

function makeContext()
   return NBodyCtx.create{
      timeEvolve  = evolveTime,
      timeBack    = revOrbTime,
      timestep    = get_timestep(),
      eps2        = get_soft_par(), 
      b           = orbit_parameter_b,
      r           = orbit_parameter_r,
      vx          = orbit_parameter_vx,
      vy          = orbit_parameter_vy,
      vz          = orbit_parameter_vz,
      sunGCDist   = SunGCDist,
      sunVelx     = SunVelx,
      sunVely     = SunVely,
      sunVelz     = SunVelz,
      criterion   = criterion,
      useQuad     = true,
      useBestLike   = use_best_likelihood,
      BestLikeStart = eff_best_like_start,
      useVelDisp    = use_vel_disps,
      useBetaDisp   = use_beta_disps,
      useBetaComp   = use_beta_comp,
      useVlos       = use_vlos_comp,
      useDist       = use_avg_dist,
      usePropMot    = use_pm_comp,
      useMomentum   = use_momentum,
      Nstep_control = timestep_control,
      Ntsteps       = Ntime_steps,
      BetaSigma     = SigmaCutoff,
      VelSigma      = SigmaCutoff,
      DistSigma     = SigmaCutoff,
      PMSigma       = SigmaCutoff,
      MomentumSigma = SigmaCutoff,
      IterMax       = SigmaIter,
      BetaCorrect   = Correction,
      VelCorrect    = Correction,
      DistCorrect   = Correction,
      PMCorrect     = Correction,
      MomentumCorrect = Correction,
      SimpleOutput  = generateSimpleOutput,
      MultiOutput   = useMultiOutputs,
      OutputFreq    = freqOfOutputs,
      InitialOutput = generateInitialOutput,
      theta         = 1.0,
      LMC           = LMC_body,
      LMCfunction   = LMC_function,
      LMCmass       = LMC_Mass,
      LMCscale      = LMC_scaleRadius,
      LMCscale2     = LMC_cutoff,
      LMCDynaFric   = LMC_DynamicalFriction,
      coulomb_log   = CoulombLogarithm,
      calibrationRuns = numCalibrationRuns,
      samplingBounds = {bound1, bound2},
      useSIDM          = UseSIDM,
      sidmNeighbors    = SIDM_neighbors,
      sidmRadius       = SIDM_interaction_radius,
      sidmCrossSection = SIDM_cross_section,
      sidmDispersion   = SIDM_dispersion,
      sidmBeta         = SIDM_beta,
      sidmVelDisp      = SIDM_vel_disp,
      sidmJeansRmax    = SIDM_jeans_rmax,
      sidmJeansRows    = SIDM_jeans_rows,
      sidmJeansRays    = SIDM_jeans_rays
   }
end



function makeBodies(ctx, potential)
  local firstModel
  local finalPosition, finalVelocity, LMCfinalPosition, LMCfinalVelocity
    if TooManyTimesteps == 1 then
        -- Setting bodies to 1 ensures worst case likelihood
        totalBodies = 2
        totalLightBodies = 1
    end

    if(run_null_potential == true and manual_bodies == true) then
        finalPosition = lbrToCartesian(ctx, Vector.create(orbit_parameter_l, orbit_parameter_b, orbit_parameter_r))
        finalVelocity = Vector.create(orbit_parameter_vx, orbit_parameter_vy, orbit_parameter_vz)
    elseif(run_null_potential == true) then
        print("placing dwarf at origin")
        finalPosition, finalVelocity = Vector.create(0, 0, 0), Vector.create(0, 0, 0)
    else 
    	if (LMC_body) then
    		finalPosition, finalVelocity, LMCfinalPosition, LMCfinalVelocity = reverseOrbit_LMC{
	            potential   = potential,
	            position    = lbrToCartesian(ctx, Vector.create(orbit_parameter_l, orbit_parameter_b, orbit_parameter_r)),
	            velocity    = Vector.create(orbit_parameter_vx, orbit_parameter_vy, orbit_parameter_vz),
	            LMCposition = Vector.create(-0.52, -40.8, -26.5),
	            LMCvelocity = Vector.create(-58.2, -231, 226),
		            LMCfunction = LMC_function,
                    LMCmass     = LMC_Mass,
                    LMCscale    = LMC_scaleRadius,
		            LMCscale2   = LMC_cutoff,
                    LMCDynaFric = LMC_DynamicalFriction,
                    coulomb_log = CoulombLogarithm,
                    ftime       = evolveTime,
	            tstop       = revOrbTime,
	            dt          = ctx.timestep / 10.0
	            }

              
	    else
	        finalPosition, finalVelocity = reverseOrbit{
	            potential = potential,
	            position  = lbrToCartesian(ctx, Vector.create(orbit_parameter_l, orbit_parameter_b, orbit_parameter_r)),
	            velocity  = Vector.create(orbit_parameter_vx, orbit_parameter_vy, orbit_parameter_vz),
	            tstop     = revOrbTime,
	            dt        = ctx.timestep / 10.0
	            }
         end
    end
    
    if(print_reverse_orbit == true) then
        local placeholderPos, placeholderVel = PrintReverseOrbit{
            potential = potential,
            position  = lbrToCartesian(ctx, Vector.create(orbit_parameter_l, orbit_parameter_b, orbit_parameter_r)),
            velocity  = Vector.create(orbit_parameter_vx, orbit_parameter_vy, orbit_parameter_vz),
            tstop     = .14,
            tstopf    = .20,
            dt        = ctx.timestep / 10.0
        }
        print('Printing reverse orbit')
    end

    if(ModelComponents == 2) then         

        firstModel = predefinedModels.mixeddwarf{
            nbody            = totalBodies,
            nbody_baryon     = totalLightBodies,
            prng             = prng,
            position         = finalPosition,
            velocity         = finalVelocity,
            comp1            = comp1,
            comp2            = comp2,
            ignore           = true,
            samplingBounds   = {bound1, bound2}
        }
        
    elseif(ModelComponents == 1) then
        firstModel = predefinedModels.plummer{ 
            nbody       = totalBodies,
            mass        = mass_l,
            scaleRadius = rscale_l,
            position    = finalPosition,
            velocity    = finalVelocity,
            ignore      = false,
            prng        = prng
        }
  
    end
  
    if(manual_bodies) then
        manualModel = predefinedModels.manual_bodies{
        body_file   = manual_body_file,
    }
         
    end
    
    if(ModelComponents > 0 and manual_bodies) then 
        return firstModel, manualModel
    elseif(ModelComponents == 0 and manual_bodies) then
        return manualModel
    elseif(ModelComponents > 0 and not manual_bodies) then
        return firstModel
    else    
        print("Don't you want to simulate something?")
    end
    
end

function makeHistogram()
    return HistogramParams.create{
     --Orphan Stream coordinate transformation angles
     phi = 128.79,
     theta = 54.39,
     psi = 90.70,
     
     -- ANGULAR RANGE AND NUMBER OF BINS
     lambdaStart = lda_lower_range,
     lambdaEnd   = lda_upper_range,
     lambdaBins  = lda_bins,
     
     betaStart = bta_lower_range,
     betaEnd   = bta_upper_range,
     betaBins  = bta_bins,

     -- Optional params
     L = {0.0, 0.0, 0.0}, --If any L components are nonzero, will use this L and LErr for momentum likelihood
     LErr = {0.0, 0.0, 0.0}, --This will overwrite any momentum values passed in through histogram. Input these as lua tables

     nRange = 0, --If non-zero, will use EMDRange values below. Overwrites values given in input histogram
     EMDRange = {} --Make sure this has an even number of elements and matches nRange. Input as a lua table
}
end



-- -- -- -- -- -- -- -- -- DWARF PARAMETERS   -- -- -- -- -- -- -- --
revOrbTime = evolveTime / time_ratio
if use_best_likelihood then
    evolveTime = (2.0 - best_like_start) * evolveTime --making it evolve slightly longer
    eff_best_like_start = best_like_start / (2.0 - best_like_start)
else
    eff_best_like_start = best_like_start
end


   

if(manual_bodies and manual_body_file == nil) then 
    print 'WARNING: No body list given. Manual body input turn off'
    manual_bodies = false  --optional body list was not included
elseif(manual_bodies and ModelComponents == 0) then
    print 'Using user inputted body list only' 
    print( manual_body_file)
elseif(manual_bodies and ModelComponents ~= 0) then
    print 'Using dwarf model and user inputted body list'
end


if(use_tree_code) then
    criterion = "TreeCode"
else
    criterion = "Exact"
end

if(print_out_parameters) then
    print('forward time=', evolveTime, '\nreverse time=',  revOrbTime)
    print('mass_l sim=', mass_l, '\nmass_d sim=', mass_d)
    print('light mass solar=', mass_l * 222288.47, '\ndark mass solar=', mass_d * 222288.47)
    print('total mass solar= ', (mass_d + mass_l) * 222288.47)
    print('rl = ', rscale_l, 'rd = ', rscale_d)
end