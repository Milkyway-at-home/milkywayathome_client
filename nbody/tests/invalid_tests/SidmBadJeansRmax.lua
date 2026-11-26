-- sidmJeansRmax must be greater than the grid's first radius (0.1 kpc) when sidmDispersion is "jeans".
prng = DSFMT.create(argSeed)
nbody = 1024

dwarfMass = 16
dwarfRadius = 0.2
eps = calculateEps2(nbody, dwarfRadius)
evolveTime = 0.01

function makeHistogram()
   return HistogramParams.create()
end

function makePotential()
   return nil
end

function makeContext()
   return NBodyCtx.create{
      timestep         = calculateTimestep(dwarfMass, dwarfRadius),
      timeEvolve       = evolveTime,
      eps2             = { eps, eps, eps },
      criterion        = "TreeCode",
      useQuad          = true,
      theta            = 1.0,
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
      useSIDM          = true,
      sidmNeighbors    = 32,
      sidmRadius       = 0.1,
      sidmCrossSection = 1.0,
      sidmJeansRmax    = 0.05
   }
end

function makeBodies(ctx, potential)
   return predefinedModels.plummer{
      nbody       = nbody,
      prng        = prng,
      position    = Vector.create(0, 0, 0),
      velocity    = Vector.create(0, 0, 0),
      mass        = dwarfMass,
      scaleRadius = dwarfRadius,
      ignore      = false
   }
end
