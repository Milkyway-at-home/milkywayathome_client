--
-- Copyright (C) 2011  Matthew Arsenault
--
-- This file is part of Milkway@Home.
--
-- Milkyway@Home is free software: you can redistribute it and/or modify
-- it under the terms of the GNU General Public License as published by
-- the Free Software Foundation, either version 3 of the License, or
-- (at your option) any later version.
--
-- Milkyway@Home is distributed in the hope that it will be useful,
-- but WITHOUT ANY WARRANTY; without even the implied warranty of
-- MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
-- GNU General Public License for more details.
--
-- You should have received a copy of the GNU General Public License
-- along with Milkyway@Home.  If not, see <http://www.gnu.org/licenses/>.
--
--

require "NBodyTesting"
SM = require "SampleModels"
SP = require "SamplePotentials"

function erf(x)       --Pulled from https://hewgill.com/picomath/lua/erf.lua.html
    -- constants
    a1 =  0.254829592
    a2 = -0.284496736
    a3 =  1.421413741
    a4 = -1.453152027
    a5 =  1.061405429
    p  =  0.3275911

    -- Save the sign of x
    sign = 1
    if x < 0 then
        sign = -1
    end
    x = math.abs(x)

    -- A&S formula 7.1.26
    t = 1.0/(1.0 + p*x)
    y = 1.0 - (((((a5*t + a4)*t) + a3)*t + a2)*t + a1)*t*math.exp(-x*x)

    return sign*y
end

function randomNBodyCtx(prng)
   if prng == nil then
      prng = DSFMT.create()
   end
   sigma = prng:random(1.5,3.0)
   correct = math.sqrt(2*3.1415926535)/(math.sqrt(2*3.1415926535)*erf(sigma/math.sqrt(2)) - 2*sigma*math.exp(-sigma*sigma/2))
   return NBodyCtx.create{
      timestep      = prng:random(1.0e-5, 1.0e-4),
      timeEvolve    = prng:random(0, 10),
      theta         = prng:random(0, 1),
      eps2          = {prng:random(1.0e-9, 1.0e-3), prng:random(1.0e-9, 1.0e-3), prng:random(1.0e-9, 1.0e-3)},
      b             = prng:random(40.0,60.0),
      r             = prng:random(10.0,30.0),
      vx            = prng:random(-200.0,200.0),
      vy            = prng:random(-200.0,200.0),
      vz            = prng:random(-200.0,200.0),
      treeRSize     = prng:randomListItem({ 4, 8, 2, 16 }),
      criterion     = prng:randomListItem({"TreeCode", "SW93", "BH86", "Exact"}),
      useQuad       = prng:randomBool(),
      BestLikeStart = prng:random(0.85,0.99),
      BetaSigma     = sigma,
      VelSigma      = sigma,
      DistSigma     = sigma,
      PMSigma       = sigma,
      MomentumSigma = sigma,
      BetaCorrect   = correct,
      VelCorrect    = correct,
      DistCorrect   = correct,
      PMCorrect     = correct,
      MomentumCorrect = correct,
      IterMax       = prng:randomListItem({ 2, 3, 4, 5 }),
      allowIncest   = true,
      quietErrors   = true,
      LMC           = prng:randomBool(),
      LMCfunction   = 1,
      LMCmass       = prng:random(1.0e5,1.0e6),
      LMCscale      = prng:random(1.0,20.0),
      LMCscale2     = prng:random(1.0,20.0),
      LMCDynaFric   = prng:randomBool(),
      coulomb_log   = 15
   }
end

function runNSteps(st, n, ctx)
   for i = 1, n do
      st:step(ctx)
   end
   return ctx, st
end

function runInterruptedSteps(st, totalSteps, ctx, prng)
   local tmpDir = os.getenv("TMP") or ""
   local checkpoint = tmpDir .. os.tmpname()
   local checks = 0

   for i = 1, totalSteps do
      st:step(ctx)
      if prng:randomBool() then
         checks = checks + 1
         local tmp = tmpDir .. os.tmpname()
         st:writeCheckpoint(ctx, checkpoint, tmp)
         ctx, st = NBodyState.readCheckpoint(checkpoint)
         os.remove(checkpoint)
      end
   end

   return ctx, st, checks
end


local nTests = 20
local prng = DSFMT.create(20251003)

for i = 1, nTests do
   local testSteps, st, stCopy
   local ctx, m
   local lmcpos, lmcvel

   m = SM.randomPlummer(prng, 500)
   ctx = randomNBodyCtx(prng)
   ctx:addPotential(SP.randomPotential(prng))

   testSteps = floor(prng:random(0, 51))

   if (ctx.LMC) then
      st = NBodyState.createRandomLMC(ctx, testSteps + 1, prng, m)
   else
      st = NBodyState.create(ctx, m)
   end

   stClone = st:clone()

   assert(st == stClone,
          string.format("Failed to properly clone state:\nstate 1 = %s\nstate 2 = %s\n",
                        tostring(st),
                        tostring(stClone))
       )

   ctx, st = runNSteps(st, testSteps, ctx)
   ctxClone, stClone, nCheckpoints = runInterruptedSteps(stClone, testSteps, ctx, prng)

   assert(ctx == ctxClone,
          string.format("Checkpointed context does not match after %d checkpoints:\nctx 1 = %s\nctx 2 = %s\n",
                        nCheckpoints,
                        tostring(ctx),
                        tostring(ctxClone))
       )

   assert(st == stClone,
          string.format("Checkpointed state does not match after %d checkpoints:\nstate 1 = %s\nstate 2 = %s\n%s",
                        nCheckpoints,
                        tostring(st),
                        tostring(stClone),
                        tostring(ctx))
       )

   local checkpoint = os.tmpname()
   st:writeCheckpointStandard(ctx, checkpoint)
   local ctxStd, stStd = NBodyState.readCheckpointStandard(checkpoint)
   os.remove(checkpoint)

   assert(ctx == ctxStd,
          string.format("Standard checkpointed context does not match:\nctx 1 = %s\nctx 2 = %s\n",
                        tostring(ctx),
                        tostring(ctxStd))
   )

   assert(st == stStd,
          string.format("Standard checkpointed state does not match:\nstate 1 = %s\nstate 2 = %s\n%s",
                        tostring(st),
                        tostring(stStd),
                        tostring(ctx))
   )
end



-- SIDM on. The scatter step draws from a generator that is saved in
-- checkpoints, so a run interrupted by checkpoints must end in exactly the
-- same state as one that is not. SIDM needs an NFW halo (Halo.nfw or
-- Halo.nfwmass); each dispersion path is covered. The cross section is large
-- so that neighbor and halo scatters both happen in a few dozen steps.
function sidmNBodyCtx(prng, dispersion)
   return NBodyCtx.create{
      timestep         = prng:random(1.0e-5, 1.0e-4),
      timeEvolve       = prng:random(0, 10),
      theta            = prng:random(0.5, 1),
      eps2             = {prng:random(1.0e-9, 1.0e-3), prng:random(1.0e-9, 1.0e-3), prng:random(1.0e-9, 1.0e-3)},
      treeRSize        = prng:randomListItem({ 4, 8, 2, 16 }),
      criterion        = prng:randomListItem({"TreeCode", "SW93", "BH86"}),
      useQuad          = prng:randomBool(),
      BetaSigma        = 2.5,
      VelSigma         = 2.5,
      DistSigma        = 2.5,
      PMSigma          = 2.5,
      MomentumSigma    = 2.5,
      BetaCorrect      = 1.111,
      VelCorrect       = 1.111,
      DistCorrect      = 1.111,
      PMCorrect        = 1.111,
      MomentumCorrect  = 1.111,
      IterMax          = 6,
      allowIncest      = true,
      quietErrors      = true,
      useSIDM          = true,
      sidmNeighbors    = prng:randomListItem({ 8, 16, 32 }),
      sidmRadius       = prng:random(0.05, 0.5),
      sidmCrossSection = 1000.0,
      sidmDispersion   = dispersion,
      sidmBeta         = prng:randomListItem({ "ludlow", "hansen-stadel", "zero" }),
      sidmVelDisp      = prng:random(50.0, 200.0),
      sidmJeansRmax    = prng:random(100.0, 400.0),
      sidmJeansRows    = prng:randomListItem({ 64, 128, 200 }),
      sidmJeansRays    = prng:randomListItem({ 7, 16, 31 })
   }
end

function sidmPotential(prng)
   local halo
   if prng:randomBool() then
      halo = Halo.nfw{ vhalo = prng:random(100.0, 200.0), scaleLength = prng:random(10.0, 25.0) }
   else
      halo = Halo.nfwmass{ mass = prng:random(1.0e6, 3.0e6), scaleLength = prng:random(10.0, 25.0) }
   end
   return Potential.create{
      spherical = Spherical.hernquist{ mass = 1.5e5, scale = 0.8 },
      disk      = Disk.miyamotoNagai{ mass = 4.5e5, scaleLength = 6.0, scaleHeight = 0.3 },
      disk2     = Disk.none{ mass = 0.0 },
      halo      = halo
   }
end

for _, dispersion in ipairs({ "jeans", "isothermal", "constant", "jeans", "isothermal", "constant" }) do
   local ctx = sidmNBodyCtx(prng, dispersion)
   ctx:addPotential(sidmPotential(prng))
   local m = predefinedModels.plummer{
      nbody       = floor(prng:random(50, 300)),
      prng        = prng,
      position    = prng:randomVector(15),
      velocity    = prng:randomVector(100),
      mass        = prng:random(5, 50),
      scaleRadius = prng:random(0.05, 0.3),
      ignore      = true          -- dark matter, so every body takes SIDM turns
   }
   local testSteps = floor(prng:random(10, 41))
   local st = NBodyState.create(ctx, m)
   local stClone = st:clone()
   local ctxClone, nCheckpoints

   ctx, st = runNSteps(st, testSteps, ctx)
   ctxClone, stClone, nCheckpoints = runInterruptedSteps(stClone, testSteps, ctx, prng)

   assert(st == stClone,
          string.format("SIDM (%s) state does not match after %d checkpoints:\nstate 1 = %s\nstate 2 = %s\n",
                        dispersion, nCheckpoints, tostring(st), tostring(stClone)))
end
