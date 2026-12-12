#! /bin/tcsh -f
# usage: launch_ntp1.csh tag   (launch.csh with the pressure branch snapshot repo_ntp1: true pressure)   (settings from settings.txt; 2 x 1 ns production, as the water-model replicates)
# settings (environment variables; see compute_settings.sourceme.template):
if (! $?BENCH) then
  setenv BENCH `dirname $0`/../..
  setenv BENCH `cd $BENCH && pwd`
endif
set S = $BENCH/water_models/scan
set L = $BENCH/water_models/opc_r2
set tag = $1
set args = `awk -v t=$tag '$1==t{$1="";print}' $S/settings.txt`
mkdir -p $S/$tag
cd $S/$tag
cp $L/1aho.pdb $L/1aho.mtz $L/user_settings.sourceme .
cp -r $L/ligands .
ln -sf ../compute_settings.sourceme .
echo "$args" >! scan_args.txt
nohup $BENCH/water_models/repo_ntp1/bulk_solvent_runme.com 1aho.pdb 1aho.mtz \
  salt=NH4,ACY salt_conc=0.68 prod_ns=1 nprod=2 max_frames=100 $args >& run.log < /dev/null &
