# sourced by queue.sh and check_nohome.sh: an environment that names only the staging directory and the local
# system.  CCP4_SCR is a short local path (/tmp/$USER): CCP4 programs given longer temporary file names behave
# differently.  Settings (environment variables): WATERBUILD, the staging directory (default: the caller's $W, else
# the current directory); WATERBUILD_PROGRAMS, the programs tree holding phenix-2.2-6143 and ccp4-9 (default
# $PROGRAMS, else /programs).
P=${WATERBUILD_PROGRAMS:-${PROGRAMS:-/programs}}
W=${W:-${WATERBUILD:-$PWD}}
CCP4_SCR=/tmp/${USER:-$(id -un)}
export HOME=$W/home OPENSSL_CONF=$P/phenix-2.2-6143/ssl/openssl.cnf
export PATH=$W/bin:$P/ccp4-9/bin:/usr/local/bin:/usr/bin:/bin
export CCP4_MASTER=$P CCP4=$P/ccp4-9 CBIN=$P/ccp4-9/bin CLIB=$P/ccp4-9/lib CLIBD=$P/ccp4-9/lib/data
export CINCL=$P/ccp4-9/include CETC=$P/ccp4-9/etc CCP4_SCR CCP4_OPEN=UNKNOWN
export PHENIX_OVERWRITE_ALL=true
mkdir -p $CCP4_SCR
unset TMPDIR PHENIX PHENIX_PREFIX PHENIX_VERSION PHENIX_ROSETTA_PATH PYTHONPATH PYTHONHOME LD_LIBRARY_PATH MMCIFDIC CLIBD_MON
unset CCP4I_TOP CCP4I_TCLTK CRANK CHTML CEXAM CCP4_HELPDIR AMBERHOME
