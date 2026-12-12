#! /bin/tcsh -f
# usage: make_all.csh tag ...   (on octamus1)  make_map.csh for each tag, all at once
# settings (environment variables; see compute_settings.sourceme.template):
if (! $?BENCH) then
  setenv BENCH `dirname $0`/../..
  setenv BENCH `cd $BENCH && pwd`
endif
set D = $BENCH/water_models/hurry
foreach t ( $argv )
  $D/make_map.csh $t >& $D/make_map_${t}.log &
end
wait
echo "maps done"
