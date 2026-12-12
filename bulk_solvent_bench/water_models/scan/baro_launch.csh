#! /bin/tcsh -f
# usage: baro_launch.csh tag   (detaches barometer.csh on this host)
# settings (environment variables; see compute_settings.sourceme.template):
if (! $?BENCH) then
  setenv BENCH `dirname $0`/../..
  setenv BENCH `cd $BENCH && pwd`
endif
cd $BENCH/water_models/scan/$1
nohup ../barometer.csh $1 >& barometer.log < /dev/null &
