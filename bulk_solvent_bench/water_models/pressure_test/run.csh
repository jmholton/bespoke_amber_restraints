#! /bin/tcsh -f
# same atoms, same volume (barostat on with taup=1e11, as the 2019 runs, so pressure is computed), restraints on vs off
# settings (environment variables; see compute_settings.sourceme.template):
if (! $?BENCH) then
  setenv BENCH `dirname $0`/../..
  setenv BENCH `cd $BENCH && pwd`
endif
cd $BENCH/water_models/pressure_test
if (-e $BENCH/compute_settings.sourceme) then
  source $BENCH/compute_settings.sourceme >& /dev/null
endif
foreach t ( restrained4 unrestrained4 )
  srun --partition=gpu --gres=gpu:1 pmemd.cuda_SPFP -O -i ${t}.in -o ${t}.out -p $BENCH/water_models/spce/hydrated.prmtop     -c $BENCH/water_models/spce/prod_10.rst7 -ref $BENCH/water_models/spce/hydrated_ref.crd -r ${t}.rst7 -inf ${t}.mdinfo &
end
wait
echo finished4
