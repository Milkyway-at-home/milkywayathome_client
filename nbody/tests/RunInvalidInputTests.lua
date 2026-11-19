
require "NBodyTesting"

local args = { ... }

assert(args and #args > 1, "There must be at least 2 arguments")

local verbose = true

local nbodyBin = args[1]

local nbodyArgs = {
   nbodyBin = nbodyBin,
   extraArgs = { "--verify-file" }
}

local failCount = 0

-- try running file verify on each given file argument
for i = 2, #args do
   print("Trying ", args[i])
   nbodyArgs.input = args[i]

   -- Judge by what --verify-file prints. io.popen gives no exit status, so
   -- the second value from runSimple is always nil.
   local output = runSimple(nbodyArgs)
   local rejected = string.find(output, "File failed", 1, true) ~= nil
                    and string.find(output, "File is OK", 1, true) == nil

   if not rejected then
      eprintf("Input '%s' should have failed but did not\n", args[i])
      failCount = failCount + 1
   else
      printf("Input '%s' failed as expected\n", args[i])
   end

   if verbose then
      io.stdout:write(output)
   end
end

eprintf("%d/%d tests failed.\n", failCount, #args - 1)

if failCount ~= 0 then
   os.exit(1)
end

