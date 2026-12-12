#! /bin/tcsh -f
# two rounds of water filling with sensible starting occupancy/B, from the original occupancy-refined runs
# settings (environment variables; see compute_settings.sourceme.template):
if (! $?BENCH) then
  setenv BENCH `dirname $0`/../..
  setenv BENCH `cd $BENCH && pwd`
endif
cd $BENCH/water_models/addwater
./round.csh 3 exocc_starthere
./round.csh 4 exocc_aw3
