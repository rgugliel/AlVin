# Testing AlVin

Compiling and running tests allow to run tests on AlVin:
- The first part is about numerical algorithms.
- The second part is about the algorithm itself.

Once the `tests` binary has been run, consider the files in `build/output` :
- delete all the .graphviz files
- compare the .coxiter files with the ones in `tests/checked` (using a tool like `meld`)