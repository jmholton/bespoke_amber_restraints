#! /bin/tcsh -f
# w1 (best example R-free) continued: same directory contents, production extended to 100 x 1 ns
# settings (environment variables; see compute_settings.sourceme.template):
if (! $?BENCH) then
  setenv BENCH `dirname $0`/../..
  setenv BENCH `cd $BENCH && pwd`
endif
if (! $?BESPOKE) then
  setenv BESPOKE `dirname $0`/../../..
  setenv BESPOKE `cd $BESPOKE && pwd`
endif
set S = $BENCH/water_models/scan
cd $S/w1_100ns
nohup $BESPOKE/bulk_solvent_runme.com 1aho.pdb 1aho.mtz \
  salt=NH4,ACY salt_conc=0.68 prod_ns=1 nprod=100 max_frames=500 watertype=opc >& run.log < /dev/null &
