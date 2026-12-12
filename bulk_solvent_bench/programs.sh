# programs.sh: bash version of programs.sourceme (same tree, same phenix link dir), for interactive use and bash
# scripts: source <bench>/programs.sh   (the MD engine settings are tcsh only)
# Settings: PROGRAMS (default /programs), BENCH (default: the directory of this file).
export PROGRAMS=${PROGRAMS:-/programs}
programs_bench=${BENCH:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}
[ -e $PROGRAMS/amber22/amber.sh ] && source $PROGRAMS/amber22/amber.sh
if [ -d $PROGRAMS/phenix-2.2-6143/phenix_bin ]; then
  export PHENIX=$PROGRAMS/phenix-2.2-6143 PHENIX_PREFIX=$PROGRAMS/phenix-2.2-6143 PHENIX_VERSION=2.2-6143
  programs_pbin=$programs_bench/programs_bin/$(echo $PROGRAMS | sed 's#^/##; s#/#_#g')/phenix-2.2-6143
  if [ ! -d $programs_pbin ]; then
    mkdir -p $programs_pbin
    for f in $PHENIX/phenix_bin/*; do ln -sf $PHENIX/bin/${f##*/} $programs_pbin/${f##*/}; done
  fi
  export PATH=$programs_pbin:$PATH
fi
if [ -e $PROGRAMS/ccp4-9/bin/ccp4.setup-sh ]; then
  source <(sed -e 's#"/programs"#"'$PROGRAMS'"#' -e "s#'/programs/#'$PROGRAMS/#" $PROGRAMS/ccp4-9/bin/ccp4.setup-sh)
fi
