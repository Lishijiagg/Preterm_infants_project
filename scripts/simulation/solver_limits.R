# ==================================================================================================================
# Solver limits shared by every script of this study.
#
# A small fraction of the linear programmes arising in these communities fail to terminate. The simulation then
# spends hours inside a single grid cell of a single time step and makes no further progress: the log stops at a
# fixed organism index, the preceding time step completed in the usual time, and the behaviour repeats at the same
# index across independent submissions of the same task. More wall time does not resolve it.
#
# A limit of ten seconds per linear programme aborts such a programme. The solver then returns a non-optimal
# status, which BacArena handles exactly as it handles the non-optimal solutions that arise whenever a cell sits in
# an environment its model cannot grow in, so no special case is needed. Programmes that solve normally take
# milliseconds, two orders of magnitude below the limit, and are therefore unaffected: a run of a subject that had
# previously stalled reproduced the organism count and the biomass of the stalled run to the digit through all
# eight time steps that the stalled run had completed, and diverged only at the step where that run stopped.
#
# The limit is set here rather than in each script so that there is a single place to change it. It has to be
# applied after sybil has been loaded, which BacArena does, so the scripts source this file after their library
# calls.
# ==================================================================================================================

SYBIL_SETTINGS("SOLVER_CTRL_PARM", list(TM_LIM = 10000))
