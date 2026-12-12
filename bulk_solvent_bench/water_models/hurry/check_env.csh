#! /bin/tcsh -f
# settings (environment variables; see compute_settings.sourceme.template):
if (! $?BENCH) then
  setenv BENCH `dirname $0`/../..
  setenv BENCH `cd $BENCH && pwd`
endif
if (-e $BENCH/compute_settings.sourceme) then
  source $BENCH/compute_settings.sourceme >& /dev/null
endif
where gemmi
alias gemmi
