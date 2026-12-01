#! /bin/tcsh -f
#
#  split crowded LJ atom types of an Amber topology so pmemd's long-range vdW correction cannot overflow
#  (see split_ljtypes.py: one LJ type with more than 46340 atoms makes pmemd print a wrong VDWAALS, EPtot and
#  pressure; supercells like 6c2r 2x2x2 read 290-385 bar high).  Does nothing when the topology is fine.
#
#  usage: split_ljtypes.com padded.parm7 [outfile=new.parm7] [check]
#         no outfile: the topology is rewritten in place, only if it needs splitting
#         check: report only; exit status 1 if pmemd would overflow
#
set parmfile = ""
set outfile = ""
set check = ""
set tempfile = /dev/shm/${USER}/temp_splitlj_$$_
mkdir -p /dev/shm/${USER}

foreach Arg ( $* )
  set Key = `echo $Arg | awk -F "=" '{print $1}'`
  set Val = `echo $Arg | awk '{print substr($0,index($0,"=")+1)}'`
  if("$Key" == "outfile") then
    set outfile = "$Val"
    continue
  endif
  if("$Arg" == "check") then
    set check = check
    continue
  endif
  if(-e "$Arg") set parmfile = "$Arg"
end
set t = $tempfile

if(! -e "$parmfile") then
  set BAD = "usage: $0 topology [outfile=new.parm7] [check]"
  goto exit
endif

# the python part lives next to this script
set script = `dirname $0`/split_ljtypes.py
if(! -e "$script") then
  set BAD = "cannot find split_ljtypes.py next to $0"
  goto exit
endif

# a python with ParmEd: Amber's, else whatever python3 is on the path
set pys = ( amber.python python3 )
if($?AMBERHOME) set pys = ( ${AMBERHOME}/bin/amber.python $pys )
set python = ""
foreach py ( $pys )
  $py -c "import parmed" >& /dev/null
  if(! $status) then
    set python = "$py"
    break
  endif
end
if("$python" == "") then
  set BAD = "no python with ParmEd (amber.python) found to split LJ types of $parmfile"
  goto exit
endif

$python $script $check $parmfile $outfile >&! ${t}split.log
set err = $status
egrep -v "[Ww]arning|warnings.warn" ${t}split.log
if("$check" != "") then
  rm -f ${t}* >& /dev/null
  exit $err
endif
if( $err ) then
  set BAD = "split_ljtypes.py failed on $parmfile"
  goto exit
endif

exit:
rm -f ${t}* >& /dev/null
if( $?BAD ) then
   echo "ERROR: $BAD"
   exit 9
endif
exit
