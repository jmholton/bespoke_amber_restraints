#! /bin/tcsh -f
#                                                                   -James Holton 7-20-26
#   Script for standard amber rigamrol given:
#    leap input file (will be copied and edited by command-line options)
#    original names PDB
#    any .mol2 and .frcmod files you need
#
#
# no Amber in the environment: try /programs/amber22 (amber.csh takes AMBERHOME from $_, which is empty in a
# non-interactive script, so source it from its own directory)
if(! $?AMBERHOME && -e /programs/amber22/amber.csh) then
  set amberhere = $cwd
  cd /programs/amber22 && source amber.csh
  cd $amberhere
endif

# locate XtalUtilities templates: bundled copy, else $AMBERHOME, else cwd
# (per D. Case: $AMBERHOME/XtalUtilities is not part of official Amber)
if(! $?src) set src = `dirname $0`/XtalUtilities
if(! -d "$src") set src = ${AMBERHOME}/XtalUtilities
if(! -d "$src") set src = .

set leapinclude = ""
if($?PHENIX) then
  if(-e ${PHENIX}/conda_base/dat/leap/cmd/) then
    set leapinclude = "-I ${PHENIX}/conda_base/dat/leap/cmd/"
  endif
endif

#set tempfile = /dev/shm/${USER}/temp_l2a$$_
set tempfile = ./temp_l2a$$_
mkdir -p /dev/shm/${USER}
mkdir -p ${CCP4_SCR}

set logfile = debuglog.log
set debug = 0

# defaults to be overridden below: run on this machine (SLURM queues etc. go in compute_settings.sourceme)
set pmemd = "pmemd.cuda_SPFP"
set pmemin = "pmemd.cuda_DPFP"
set sander = "sander"

# how far to go in MD setup
set Stages = ""

# exit if bad clashes
set ignore_clash = 0

# reject crystallographic waters that clash with protein (whole residue dropped).  The
# clash is only visible on the complete built model, so this runs after tleap.  Meant for
# rough/incomplete models (e.g. hurry mode, where tleap rebuilds missing side chains that
# can overlap waters).  No-op on a clean model.  clash_dist = overlap distance (A).
set declash_waters = 0
set clash_dist = 1.2

# protein force field: the leaprc tleap sources first (e.g. oldff/leaprc.ff99SB).  The tleap stub (leapfile=) must
# not source another protein force field or its add-ons (ff19SB: frcmod.ff19SBmodAA, mod_amino19.lib)
set leaprc = leaprc.protein.ff19SB
# water model to use
set watertype = opc
# flexible water is only valid for spcfw; all other (rigid) models force this to 0 below
set flexwater = 0

# disable net-force correction that seems to lead to sloshing
set netfrc = 0

# input defaults
set pdbfile = refmacout.pdb
set refpointspdb = ""
set mtzfile = refmacout.mtz
set leapfile = xtal_tleap.in
set outprefix = ""
set cut    = 9           # electrostatics switch-over distance
set dt     = 0.002       # in picoseconds
set gamma_ln    = 1.0    # thermostat coupling
set min_ns      = 0.02   # in nanoseconds
set cool_ns     = 0.2    # in nanoseconds
set heat_ns     = 2.0    # in nanoseconds
set equi_ns     = 2.0    # in nanoseconds
set prod_ns     = 100    # in nanoseconds
set ncyc   = 0   # cycles of SD before CG
set ntpr   = 100 # print out every ntpr
set ntf    = 1   # 1= no shake ; 2=shake ; 3= no bond energy ; 4= no H angle
set ntc    = 1   # 1= no shake ; 2=fixed C-H ; 3=fixed bonds 

# reduce step size for some things
set cool_slowdown = 10
set heat_slowdown = 4
set equi_slowdown = 2

# add and then delete dummy waters
set padwater = 0
# B factor of the padding waters, which every water hydration adds later inherits (it was 999, which still renders as
# a broad ~8 A blob rather than nothing)
set padwater_B = 50

# use reduced charges - not supported anymore?
set redq = 0

# allow providing per-atom restraints in format: atom ordinalresid weight
set restraint_file = ""
# allow keyword specification to protonate specific residues
set protons_files = ""


# defaults for single-line overall restraints
set restrainedatoms = "@C=,N=,O=,S="
set restrainedatoms = "! @H= & ! @EP="
set restrainedatoms = "! @H= & ! @EP= & ! :WAT"
set restraint_range = "all"

# restraint weight modifiers
set restraint_mult = 1
set restraint_wt = 1
set pdbscale = 1


# supercell stuff
set shanB = 5
set super_mult = ( 1 1 1 )
set smallSG    = ""
set nsymops = ""

# simulation temperature target
set temperature = 287
set barostat = 1

# extra weight for proper side of barriers
set chiral_weight = 10
set omega_weight = 5
set restrain_omega = 0

foreach sourceme ( compute_settings.sourceme xtal_properties.sourceme user_settings.sourceme )
   if(-e $sourceme ) then
      echo "sourcing $sourceme"
      source $sourceme
   endif
end

echo "command-line arguments: $* "

foreach Arg ( $* )
    set arg = `echo $Arg | awk '{print tolower($0)}'`
    set assign = `echo $arg | awk '{print ( /=/ )}'`
    set Key = `echo $Arg | awk -F "=" '{print $1}'`
    set Val = `echo $Arg | awk '{print substr($0,index($0,"=")+1)}'`
    set Csv = `echo $Val | awk 'BEGIN{RS=","} {print}'`
    set key = `echo $Key | awk '{print tolower($1)}'`
    set val = `echo $Val | awk '{print tolower($1)}'`
    set num = `echo $Val | awk '{print $1+0}'`
    set int = `echo $Val | awk '{print int($1+0)}'`

    if( $assign ) then
      # re-set any existing variables
      set test = `set | awk -F "\t" '{print $1}' | egrep "^${Key}"'$' | wc -l`
      if ( $test ) then
          set $Key = $Val
          echo "$Key = $Val"
          continue
      endif
    endif
    if("$key" =~ *.pdb && ! $assign ) set pdbfile = "$arg"
    if("$key" == "pdbfile") set pdbfile = "$Val"
    if("$key" =~ *.mtz && ! $assign ) set mtzfile = "$arg"
    if("$key" == "mtzfile") set mtzfile = "$Val"
    if("$Val" =~ *.pdb && "$key" == "refpoints") set refpointspdb = "$Val"
    if("$Val" =~ *.pdb && "$key" =~ cation*) set cationpdb = "$Val"
    if("$Val" =~ *.pdb && "$key" =~ anion*) set anionpdb = "$Val"
    if("$key" == "leapfile") set leapfile = "$Val"
    if("$Val" =~ *.tleap) set leapfile = "$Val"
    if("$Val" =~ *.in) set leapfile = "$Val"
    if("$key" =~ restrain* && "$key" =~ *file) set restraint_file = "$Val"
    if("$key" =~ proton*) set protons_files = ( $protons_files "$Val" )


    if("$key" == "watertype") then
      if(-e ${AMBERHOME}/dat/leap/cmd/leaprc.water.${Val} ) then
        set watertype = "$Val"
      else
        echo "WARNING: $Val is not a Valid watertype"
      endif
    endif
    if("$key" == "cut") set cut = "$Val"
    if("$key" == "dt") set dt = "$Val"
    if("$key" == "ncyc") set ncyc = "$Val"
    if("$key" == "ntpr") set ntpr = "$Val"
    if("$key" == "ntc") set ntc = "$Val"
    if("$key" == "ntf") set ntf = "$Val"
    if("$key" == "min_ns") set min_ns = "$Val"
    if("$key" == "cool_ns") set cool_ns = "$Val"
    if("$key" == "heat_ns") set heat_ns = "$Val"
    if("$key" == "equi_ns") set equi_ns = "$Val"
    if("$key" == "prod_ns") set prod_ns = "$Val"

    if("$key" == "declash_waters") set declash_waters = "$Val"
    if("$key" == "clash_dist") set clash_dist = "$Val"
    if("$key" == "ignore_clash") set ignore_clash = "$Val"

    if("$key" == "redq") set redq = "$Val"
    if("$key" == "restraint_file") set restraint_file = "$Val"

    if("$key" == "pdbfile") set pdbfile = "$Val"
    if("$key" == "outprefix") set outprefix = "$Val"
    if("$key" == "tempfile") set tempfile = "$Val"
    if("$key" == "debug") set debug = 1

    if("$key" == "pmemd") set pmemd = "$Val"
    if("$key" == "stages") set Stages = ( $Stages $Csv )
end


if( "$Stages" == "" ) then
    set Stages = ( Min0 Min Cool Heat HeatMin Equi EquiMin Prod ProdMin )
endif

# use a barostat or not
set ntb = "ntb=1,ntp=0"
if( $barostat ) then
#   set ntb = "ntb=2,ntp=4"
   set ntb = "ntb=2,ntp=1,barostat=1,taup=99999999999"
endif

# ntb=2 is required to monitor the pressure, but also implies changing volume
# ntb=1,ntp=0             -> periodic boundary, no pressure reporting - faster
# ntp=1                   -> isotropic pressure scaling - changes volume
# ntb=2,ntp=0             -> not allowed
# ntb=2,ntp=1,taup=999999 -> pressure regulation without actually regulating (barostat=1: Berendsen; the
#                            Monte Carlo barostat ignores taup).  Reads the true pressure; ~10% slower than ntp=4
# ntb=2,ntp=2,taup=999999 -> pressure regulation without actually regulating
# ntb=2,ntp=4             -> md towards a target volume (target_a/b/c in &ewald, "not for production"); with no
#                            target it keeps the volume, but its PRESS reads ~N_water kT/V high (PRESSURE.md)


if( $debug ) then
    set tempfile = tempfile
endif

# shorthand
set t = "$tempfile"


cat << EOF
Stages = $Stages
pdbfile = $pdbfile
refpoints = $refpointspdb
protons = $protons_files

outprefix = $outprefix
tempfile = $tempfile
EOF

if("$refpointspdb" != "" && ! -e "$refpointspdb") then
  set BAD = "refpointspdb: $refpointspdb does not exist"
  goto exit
endif
foreach file ( $protons_files ) 
 if(! -e "$file" ) then
  set BAD = "protonation file: $file does not exist"
  goto exit
 endif
end


# get the cell
set CELL = `awk '/^CRYST1/{print $2,$3,$4,$5,$6,$7}' $pdbfile`
echo $CELL |\
awk 'NF==6{s=atan2(1,1)/45; A=cos(s*$4); B=cos(s*$5); G=cos(s*$6); \
 skew = 1 + 2*A*B*G - A*A - B*B - G*G ; if(skew < 0) skew = -skew;\
 printf("%.3f",$1*$2*$3*sqrt(skew))}' |\
cat >! ${t}volume
set CELLvolume = `cat ${t}volume`
rm -f ${t}volume



# strip out distractions
egrep "^CRYST|^ATOM|^HETAT|^SSBO|^LINK" $pdbfile |\
awk '{print substr($0,1,80)}' >! ${t}orig.pdb

touch ${t}refpoints.pdb
if(-e "$refpointspdb") then
    echo "combining $refpointspdb with $pdbfile for reference structure"
    combine_pdbs_runme.com $refpointspdb $pdbfile \
      printref=1 \
      outfile=${t}refpoints_in_start.pdb >> $logfile
  egrep "^CRYST|^ATOM|^HETAT|^SSBO|^LINK" ${t}refpoints_in_start.pdb |\
  awk '{print substr($0,1,80)}' >! ${t}refpoints.pdb
endif



# get the disulfides from refmac output
egrep "^SSBOND" $pdbfile |\
awk '{print $4,$5,$7,$8}' | sort -u | sort -g >! ${t}disulfides.txt
set test = `cat ${t}disulfides.txt | wc -l`
echo "found $test SSBONDs in $pdbfile" 
if("$test" == "0") then
    # do something clever?
    echo "looking for S-S bonds..."
    # distang wants 4-digit residue numbers, so it gets the Cys SG atoms under made-up names (the residue's
    # position in the file, 9999 to a chain), and S_names.txt turns its answers back into the model's own chain
    # and residue numbers.  (convert_pdb renumbering used to do this, but its chain breaks fall in different
    # places from the model's once a model has more than 9999 residues, e.g. a 384-copy 1aho supercell.)
    cat $pdbfile |\
    awk -v names=${t}S_names.txt 'BEGIN{ABC="ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz"}\
     /^CRYST/{print} ! /^ATOM|^HETAT/{next}\
     {id=substr($0,18,10)} id!=p{++ord;p=id}\
     substr($0,13,4)==" SG "{c=substr(ABC,int((ord-1)/9999)+1,1);r=(ord-1)%9999+1;\
       printf("%s%s%4d %s%10s S\n",substr($0,1,21),c,r,substr($0,28,39),"");\
       print c,r,substr($0,22,1),substr($0,23,4)+0 > names}' |\
    cat >! ${t}S.pdb
distang xyzin ${t}S.pdb << EOF >&! ${t}distang
SYMM 1
DIST ALL
RADII S 1.2
DMIN 0.8
END
EOF
    awk '$3==$7 && $3=="SG"{print $4,$2,$8,$6}' ${t}distang |\
    awk 'FILENAME==ARGV[1]{o[$1" "$2]=$3" "$4;next}\
      ($1" "$2 in o) && ($3" "$4 in o){print o[$1" "$2],o[$3" "$4]}' ${t}S_names.txt - |\
    sort -u |\
    awk '! seen[$1,$2,$3,$4]{print;++seen[$1,$2,$3,$4];++seen[$3,$4,$1,$2]}' |\
    sort -k2g >! ${t}disulfides.txt
    set test = `cat ${t}disulfides.txt | wc -l`
    echo "found $test disulfides with distang" 
endif

cat ${t}disulfides.txt |\
awk 'NF>=2{print "CYX",$1 $2;print "CYX",$3 $4}' |\
cat >! ${t}disulfides_protonation.txt
set protons_files = ( $protons_files ${t}disulfides_protonation.txt )



# try to predict what tleap is going to do
# amber wants N-ternimal NH3 labelled H1 H2 H3
# refmac labels N-terminal NH3 as H H2 H3
foreach suffix ( orig refpoints )
# cat $protons_files ${t}${suffix}.pdb |\
# convert_pdb.awk -v output=amber -v norenamelig=1 \
#    -v renumber=ordinal,watS,w4,chainrestart -v fixEe=1 -v append=ordresnum |\
# egrep -v "^END" >! ${t}renumbered_${suffix}.pdb
 cat $protons_files ${t}${suffix}.pdb |\
 convert_pdb.awk -v output=amber -v norenamelig=1 \
    -v fixEe=1 -v append=ordresnum |\
 egrep -v "^END" >! ${t}renumbered_${suffix}.pdb
end





if( $redq ) then
   set places = `echo $leapinclude | awk '{$1="";print}'`
   set file = `which tleap`
   set dir  = `echo $file | awk '{gsub("bin/tleap$","");print}'`
   set dirs = `ls -1d ${dir}/*/leap/ |& grep $dir`
   set places = ( `dirname $file` $places )
   if( $?MSANDERHOME ) then
      set dirs = `ls -1d ${MSANDERHOME}/*/leap/* |& grep leap`
      set places = ( $places $dirs )
   endif
   if( $?AMBERHOME ) then
      set dirs = `ls -1d ${AMBERHOME}/*/leap/* |& grep leap`
      set places = ( $places $dirs )
   endif
   foreach place ( $places )
      echo "checking $place"
      if( -r ${place}/leaprc.ff14SB.redq ) set leaprc = leaprc.ff14SB.redq
      if( -r ${place}/oldff/leaprc.ff14SB.redq ) set leaprc = oldff/leaprc.ff14SB.redq
      if( $leaprc =~ *redq ) break
   end
   if( $leaprc =~ *redq ) then
     echo "found $leaprc in $place"
   else
     set BAD = "could not find redq leaprc"
     goto exit
   endif
endif

# use tleap to set up force field
cat << EOF >! ${t}tleap.in
source $leaprc
source leaprc.water.${watertype}
EOF

# Only spcfw is parameterized for flexible water; every other model (OPC, OPC3,
# SPC/E, TIP3P, ...) is rigid and must stay rigid (SHAKE/settle).  Never enable
# FlexibleWater for a rigid model.  -- per D. Case (Amber)
if( $watertype != spcfw ) then
   set flexwater = 0
endif

if( $flexwater ) then
   echo "set default FlexibleWater on" >> ${t}tleap.in
endif

if(-e "$leapfile") then
  cat $leapfile |\
  awk 'tolower($0) ~ /^x = loadpdb |^save|^quit|^charge /{$0="#"$0}\
       tolower($0) ~ /^set x /{$0="#"$0}\
       tolower($0) ~ /^source/ && /water/{$0="#"$0}\
    {print}' |\
  cat >> ${t}tleap.in
endif

if( ! $flexwater ) then
   egrep -vi "FlexibleWater on" ${t}tleap.in >! ${t}.txt
   mv ${t}.txt ${t}tleap.in
endif

# remove duplicates
cat ${t}tleap.in |\
awk '/^source/ && seen[$0]{next}\
  {print}\
  {++seen[$0]}' |\
cat >! ${t}new.in
mv ${t}new.in ${t}tleap.in

# tleap's x.N is the Nth residue of the loaded unit: the residue's position in tleapme.pdb, which is
# renumbered_orig.pdb with TER cards added.  Look each disulfide's residues up there by chain and number (the
# residue number alone is only right for a single chain numbered from 1).
awk 'FILENAME==ARGV[1]{if(! /^ATOM|^HETAT/)next; id=substr($0,18,10); if(id!=p){++ord;p=id};\
       if(substr($0,18,3)~/^CY/){k=substr($0,22,1)" "(substr($0,23,4)+0); if(!(k in o))o[k]=ord}; next}\
  NF>=4{a=$1" "($2+0);b=$3" "($4+0);\
    if((a in o) && (b in o)){print "bond x."o[a]".SG","x."o[b]".SG"}\
    else print "WARNING: disulfide",a,"-",b,"not found in the model" > "/dev/stderr"}' \
  ${t}renumbered_orig.pdb ${t}disulfides.txt >! ${t}disulfides_tleap.in

echo 'x = loadPdb "'${t}'tleapme.pdb"' >> ${t}tleap.in
cat ${t}disulfides_tleap.in >> ${t}tleap.in

cat << EOF >> ${t}tleap.in
set x box { $CELL[1] $CELL[2] $CELL[3] }
set default nocenter on
saveAmberParm x ${t}tleaped.parm7 ${t}tleaped.rst7
#savePdb x ${t}tleap0.pdb
quit
EOF


# Turn every real backbone break - a missing loop, or supercell copies that were
# renumbered into one continuous chain - into a genuine TER, so tleap caps the
# fragments instead of building a peptide bond straight across the gap (a 20-130 A
# "bond" that then wrecks the geometry).  No-op on a complete, OXT-capped model.
egrep -v "^END" ${t}renumbered_orig.pdb |\
ter_at_breaks.awk >! ${t}tleapme.pdb
if( $padwater > 0 ) then

  echo "padding with $padwater extra waters at B $padwater_B"
  echo $padwater $padwater_B |\
  awk '{for(i=1;i<=$1;++i){\
    j=i%10000;\
    printf("ATOM      1  O   WAT z%4d       0.000   0.000   0.000  1.00%6.2f\n",j,$2);;\
    print "TER";\
    }}' >> ${t}tleapme.pdb

   # come up with names for new waters that dont conflict with provided names
   egrep "WAT|HOH" ${t}renumbered_orig.pdb >! ${t}oldwater.pdb

   egrep "WAT|HOH" ${t}tleapme.pdb |\
    convert_pdb.awk -v renumber=ordinal,watS,w4,chain,chainrestart |\
   cat >! ${t}water_autonames.pdb

   set lastwater = `tail ${t}oldwater.pdb | awk '/^ATOM|^HETAT/{print $NF}' | tail -n 1`
   # padding waters: at the origin, occupancy 1, B padwater_B
   awk -v B=$padwater_B '/^ATOM|^HETAT/ && substr($0,31,8)+0==0 && substr($0,39,8)+0==0 && substr($0,47,8)+0==0 && substr($0,55,6)+0==1 && substr($0,61,6)+0==B' ${t}water_autonames.pdb >! ${t}pad_waters.pdb

   cat ${t}oldwater.pdb ${t}pad_waters.pdb |\
   convert_pdb.awk -v dedupe=1 |\
   awk -v B=$padwater_B '/^ATOM|^HETAT/ && substr($0,31,8)+0==0 && substr($0,39,8)+0==0 && substr($0,47,8)+0==0 && substr($0,55,6)+0==1 && substr($0,61,6)+0==B' |\
   awk -v oresnum=$lastwater '{print $0,"       ",++oresnum}' >! ${t}new_waters.pdb

#   awk '/^ATOM|^HETAT/{print substr($0,1,80)}' ${t}water_autonames.pdb >! one.pdb
#   awk '/^ATOM|^HETAT/{print substr($0,1,80)}' ${t}unique_waters.pdb >! two.pdb
#   awk '/^ATOM|^HETAT/{print substr($0,1,80)}' ${t}oldwater.pdb ${t}new_waters.pdb >! three.pdb

endif
touch ${t}new_waters.pdb


if( $debug && -e ${t}tleaped.rst7 && -e ${t}xtal.prmtop ) then
  echo "DEBUG: re-using ${t}tleaped.rst7 and ${t}xtal.prmtop"
else
  rm -f ${t}tleaped.rst7 > /dev/null
  #if(! -e leap.log) ln -sf /dev/null leap.log
  echo "running tleap"
  tleap -f ${t}tleap.in $leapinclude >&! ${t}tleap.out 
  awk -v t=$t '{gsub(t,"");print}' ${t}tleap.in >! tleap.in
endif

if(! -e ${t}tleaped.rst7 ) then
    set BAD = "tleap failed"
    goto exit
endif

# tleap's "set x box" is orthogonal: a non-orthogonal cell (monoclinic 7KR0, beta 103.56) would be imaged as a
# rectangular box and its copies overlap across the cell edges.  Put the angles into the restart (ChBox; every
# later restart and PDB inherits them from there) and beta into the topology's BOX_DIMENSIONS
set nonortho = `echo $CELL | awk '{print ($4!=90 || $5!=90 || $6!=90)}'`
if( $nonortho ) then
  echo "non-orthogonal cell: setting box angles $CELL[4] $CELL[5] $CELL[6]"
  ChBox -c ${t}tleaped.rst7 -o ${t}chbox.rst7 -X $CELL[1] -Y $CELL[2] -Z $CELL[3] \
    -al $CELL[4] -bt $CELL[5] -gm $CELL[6] >&! ${t}chbox.log
  if( $status || ! -s ${t}chbox.rst7 ) then
    set BAD = "ChBox failed (see ${t}chbox.log)"
    goto exit
  endif
  mv ${t}chbox.rst7 ${t}tleaped.rst7
  awk -v beta=$CELL[5] '/^%FLAG/{f=($2=="BOX_DIMENSIONS");print;next} /^%FORMAT/{print;next}\
    f{$0=sprintf("%16.8E",beta) substr($0,17);f=0} {print}' ${t}tleaped.parm7 >! ${t}chbox.parm7
  mv ${t}chbox.parm7 ${t}tleaped.parm7
endif

# pmemd's long-range vdW correction multiplies LJ atom-type counts as 32-bit integers, so once one type has more
# than 46340 atoms (big supercells: 6c2r 2x2x2, 1aho 4x4x6) it prints a wrong VDWAALS and a pressure 300-700 bar
# high.  Split crowded types into exact copies here, before padded.parm7 and xtal.prmtop are made from this
# topology: strips by cpptraj V7 and ParmEd keep the copies apart.  Small systems are left as they are.
split_ljtypes.com ${t}tleaped.parm7
if( $status ) then
  set BAD = "split_ljtypes.com failed on the tleap topology"
  goto exit
endif

set charge = `awk '/unperturbed charge/{gsub("[)(]","");print $7}' ${t}tleap.out | tail -n 1`
if( "$charge" == "" ) set charge = 0
echo "net charge: $charge"

set test = `awk '/Added missing heavy atom/' ${t}tleap.out | wc -l`
if( $test ) then
    echo  "WARNING: tleap changed heavy atoms - name inheritance may not work"
endif

# tleap caps every protein C-terminus with an OXT.  ter_at_breaks.awk (above) has
# already inserted a TER at every genuine backbone break, so tleap should cap
# exactly those TER-delimited protein segments: a model that merely lacked terminal
# oxygens (e.g. a raw deposit in hurry mode, or a break we deliberately terminated)
# just gets one OXT per segment, which is expected.  Flag only the pathological
# case - tleap capping MORE C-termini than there are protein segments in the model.
set noxt = `awk '/Added missing heavy atom/' ${t}tleap.out | grep -c OXT`
set nseg = `egrep "^ATOM|^HETAT|^TER" ${t}tleapme.pdb | awk 'substr($0,13,4)==" CA "{inprot=1} /^TER/{if(inprot){n++;inprot=0}} END{if(inprot)n++;print n+0}'`
if( $noxt > $nseg ) then
    set BAD = "ERROR: tleap capped $noxt C-termini but the model has only $nseg protein segments - unmarked chain break"
    goto exit
endif
if( $noxt ) echo "tleap capped $noxt protein C-termini (of $nseg marked segments; breaks became terminations)"

chbox:





# write inputfile for cpptraj to extract pdbs
cat << EOF >! ${t}cpptraj_stage.in
parm ${t}xtal.prmtop
trajin ${t}tleaped.rst7 1 1
outtraj ${t}tleaped.pdb include_ep sg "P 1"
go
EOF

# convert back to PDBs
cp ${t}tleaped.parm7 ${t}xtal.prmtop
awk -v stage=tleaped '{gsub("tleaped",stage);print}' ${t}cpptraj_stage.in |\
cpptraj >> $logfile

# space group does not come through this way
#echo | cpptraj -p ${t}tleaped.parm7 -y ${t}tleaped.rst7 -ya "1 1" \
#  -x ${t}tleaped.pdb -xa 'include_ep sg "P 1"' >> $logfile

# count residues in last column
convert_pdb.awk -v fixEe=1 \
  -v append=ordresnum ${t}tleaped.pdb >! ${t}tleaped_labeled.pdb


# convert back to refmac-compatible PDBs
#awk -v stage=tleaped '{gsub("tleaped",stage);print}' ${t}cpptraj_stage.in |\
#cpptraj >> $logfile
#convert_pdb.awk -v renumber=ordinal,w4,watS,chain,chainrestart -v fixEe=1 \
#  -v append=ordresnum ${t}tleaped.pdb >! ${t}tleaped_renumbered.pdb


echo "mapping original atom labels onto amber coordinates in orignames.pdb"
# map all names back to original file using xyz coordinates, extrapolating any added hydrogens
egrep "^SSBOND|^LINK" ${t}orig.pdb >! ${t}tleaped_orignames.pdb
convert_pdb.awk -v append=ordresnum ${t}orig.pdb ${t}new_waters.pdb |\
awk '/^ATOM|^HETAT/{print $0,"ORIG"}' |\
cat - ${t}tleaped_labeled.pdb |\
awk '/^TER/{print "TER";next}\
  ! /^ATOM|^HETAT/{print;next}\
     {conf=substr($0,17,1);chain=substr($0,22,1);\
      resnum=substr($0,23,8);\
      occ=substr($0,55,6);B=substr($0,61,6);\
      atom=atm=substr($0,13,4);gsub(" ","",atm);\
      type=typ=substr($0,18,4);gsub(" ","",typ);\
      xyz=substr($0,31,24);\
      x=substr($0,31,8)+0;y=substr($0,39,8)+0;z=substr($0,47,8)+0;zeroxyz=0;\
      id=atm" "typ" "chain" "resnum;}\
  x==0 && y==0 && z==0 && /O   HOH/{++zeroxyz}\
  $NF=="ORIG"{oorn=$(NF-1);orig_ordresnum[id]=oorn;repid[oorn]=id;\
      orig_chain[id]=chain;orig_resnum[id]=resnum;\
      orig_atom[id]=atom;orig_typ[id]=typ;orig_type[id]=type;\
      orig_conf[id]=conf;orig_B[id]=B;\
      if(! zeroxyz){orig_id[xyz]=id;orig_id[x,y,z]=id};next}\
    {ordresnum=$NF;pre=substr($0,1,12);rest=substr($0,67,12);\
      isH=(atm ~ /^H/ || atm == "EPW" || atm == "Y1");inherit=0;\
      if(orig_id[xyz]!=""){id=orig_id[xyz]}\
      if(orig_id[x,y,z]!=""){id=orig_id[x,y,z]}\
      if( zeroxyz ){oorn=ordresnum;id=repid[oorn]}\
      if(orig_conf[id]==""){print "REMARK WARNING",id,"at",x,y,z,", orig id not found"}\
      if(orig_conf[id]!=""){oorn=orig_ordresnum[id];repid[oorn]=id}\
      if(orig_conf[id]=="" && typ==orig_typ[repid[oorn]]){\
        id=repid[oorn];++inherit;\
         print "REMARK inheriting from",id}\
      if(orig_conf[id]!=""){\
        conf=orig_conf[id];B=orig_B[id];oorn=orig_ordresnum[id];\
        type=orig_type[id];chain=orig_chain[id];resnum=orig_resnum[id];\
        if(! inherit){atom=orig_atom[id]};\
      }\
      printf("%s%s%s%s%s%s%s%s%s%s %10s %10s\n",pre,atom,conf,type,chain,resnum,xyz,occ,B,rest,oorn,ordresnum)}' |\
cat >> ${t}tleaped_orignames.pdb

if( 0 ) then
  # check padded re-numbering makes sense - does not work yet
  set maxchain4resnum = `awk '! /^ATOM/{next} substr($0,22,1)=="A"{print substr($0,23,6)}' ${t}orig.pdb | tail -n 1`
  egrep -hv "^REMARK" ${t}orig.pdb |\
   filter_pdb.awk -v only=protein |\
   awk '{print substr($0,1,80)}' |\
   convert_pdb.awk -v renumber=ordinal,w4,watS,chain,chainrestart \
    -v append=ordresnum \
    -v maxchain4resnum=$maxchain4resnum |\
  cat >! ${t}padded_renumbered.pdb
  rmsd  ${t}tleaped_orignames.pdb ${t}padded_renumbered.pdb
endif

egrep -v "^REMARK" ${t}tleaped_orignames.pdb >! orignames.pdb

egrep "WARNING" ${t}tleaped_orignames.pdb | egrep -v "EPW|Y1|WARNING H. HOH" | egrep -v "at 0 0 0"

# rmsd $pdbfile orignames.pdb 
# awk 'substr($0,77,2)!~/ H|XP/' $pdbfile orignames.pdb | rmsd


if( $padwater > 0 ) then
  echo "stripping out padding"
  cp ${t}tleaped.parm7 ${t}padded.parm7
  cp ${t}tleaped.rst7 ${t}padded.crd
  cp orignames.pdb ${t}padded_orignames.pdb
  set nres0 = `echo list | cpptraj -p ${t}padded.parm7 | awk '$11=="res,"{print $10}' | head -n 1`
  set stripmsk = `echo $nres0 $padwater | awk '{print $1-$2+1"-"$1}'`
  cpptraj -p ${t}padded.parm7 -y ${t}padded.crd << EOF >&! ${t}strip.log
strip :$stripmsk
trajout ${t}start.rst7
EOF
  if( $status ) then
      set BAD = "padding strip failed"
      goto exit
  endif
  # the topology separately: cpptraj before V7.00.0 drops the CMAP terms (ff19SB backbone phi/psi) on any strip
  parmstrip_runme.com ${t}padded.parm7 mask=:$stripmsk outfile=${t}xtal.prmtop
  if( $status ) then
      set BAD = "padding strip of the topology failed"
      goto exit
  endif

  egrep "^CRYST|^ATOM|^HETAT" ${t}padded_orignames.pdb |\
  awk -v m=$stripmsk '$NF+0>=m+0{exit} {print}' |\
  cat >! ${t}start_orignames.pdb

  # using crd messes up cell box, so...
  # check
  echo | cpptraj -p ${t}xtal.prmtop -y ${t}start.rst7 -x ${t}test.pdb >> ${t}strip.log
  echo "should be same xyz:"
  egrep "O   WAT" ${t}test.pdb | tail -n 1
  egrep "O   WAT" ${t}renumbered_orig.pdb | tail -n 1
else
  cp ${t}tleaped.parm7 ${t}xtal.prmtop
  cp ${t}tleaped.rst7 ${t}start.rst7
endif


# --- reject crystallographic waters that clash with protein -----------------------
# The clash is against tleap-rebuilt side chains, so it only shows up on the complete
# built model (here).  Drop the whole offending water residue -- waters are expendable
# and pad-waters refill the voids -- instead of aborting the run.  Enabled with
# declash_waters=1 (the examples turn it on in hurry mode, whose rough deposit-expanded
# model keeps incomplete side chains that tleap rebuilds into nearby waters).  A clean
# refined model has no such clashes, so this is a no-op there.  Crystallographic waters
# precede the appended pad waters, so their residue indices are the same in the pad-
# stripped topology and in the full orignames.pdb -- one index list strips both.
if( "$declash_waters" != "0" && -e ${t}start_orignames.pdb ) then
  echo "declash_waters: scanning for crystallographic waters clashing with protein (< $clash_dist A)"
  # Detect with gemmi contact (applies periodic imaging, like the per-stage clash check)
  # so we also catch waters that only clash across a cell boundary -- a plain cpptraj
  # distance mask does not image and would miss those.  gemmi columns: atom1 resname
  # [18,3] chain+resnum [22,5]; atom2 resname [48,3] chain+resnum [52,5].
  gemmi contact -d $clash_dist --sort ${t}start_orignames.pdb >&! ${t}declash.log
  egrep -v "^#|^CRYST|^REMARK|^SSBO|^LINK" ${t}declash.log |\
  awk '{r1=substr($0,18,3);c1=substr($0,22,5);r2=substr($0,48,3);c2=substr($0,52,5)}\
    r1=="HOH"||r1=="WAT"{print c1}\
    r2=="HOH"||r2=="WAT"{print c2}' |\
  sort -u >! ${t}clashwater_labels.txt
  # map each clashing-water orig chain+resnum to its amber residue index (order in
  # start_orignames), which is what cpptraj strip uses.  Read the label file as the FIRST
  # awk file (FNR==NR) -- NOT by field count -- because a 3-digit resnum label contains a
  # space ("S 131") and would otherwise be missed.
  awk 'FNR==NR{want[$0]=1;next}\
    ! /^ATOM|^HETAT/{next}\
    {id=substr($0,22,9);lbl=substr($0,22,5); if(id!=last){++ares;last=id}}\
    want[lbl] && ! seen[ares]{seen[ares]=1;print ares}' \
    ${t}clashwater_labels.txt ${t}start_orignames.pdb |\
  sort -un |\
  awk 'NR>1{printf ","}{printf "%s",$1}END{print ""}' >! ${t}clashres.txt
  set clashres = `cat ${t}clashres.txt`
  if( "$clashres" != "" ) then
    set nclash = `echo "$clashres" | awk -F "," '{print NF}'`
    echo "  dropping $nclash protein-clashing water residue(s)"
    cpptraj -p ${t}xtal.prmtop -y ${t}start.rst7 >>& ${t}declash.log << EOF
strip :${clashres}
trajout ${t}declashed.rst7
EOF
    if( $status || ! -e ${t}declashed.rst7 ) then
      set BAD = "water-declash strip failed"
      goto exit
    endif
    parmstrip_runme.com ${t}xtal.prmtop mask=:${clashres} outfile=${t}declashed.parm7
    if( $status ) then
      set BAD = "water-declash strip of the topology failed"
      goto exit
    endif
    mv ${t}declashed.parm7 ${t}xtal.prmtop
    mv ${t}declashed.rst7 ${t}start.rst7
    # drop the same residues from the orig-name reference files, matched by amber-residue
    # order, so they stay atom-for-atom consistent with the stripped topology
    foreach onf ( ${t}start_orignames.pdb orignames.pdb )
      if(! -e $onf) continue
      echo "$clashres" |\
      cat - $onf |\
      awk 'NR==1{n=split($0,a,",");for(i=1;i<=n;++i)d[a[i]]=1;next}\
        ! /^ATOM|^HETAT/{print;next}\
        {id=substr($0,22,9); if(id!=last){++ares;last=id}}\
        ! d[ares]{print}' |\
      cat >! ${t}declashed_onf.pdb
      mv ${t}declashed_onf.pdb $onf
    end
  else
    echo "  no protein-clashing waters found"
  endif
endif
# ---------------------------------------------------------------------------------



# no need to tleap reference, we can simply convert the pdb
if(-e "$refpointspdb") then
    # convert reference model
    echo "creating ref.crd"
    echo "combining $refpointspdb with orignames.pdb for reference structure"
    combine_pdbs_runme.com $refpointspdb ${t}start_orignames.pdb \
      printref=1 \
      outfile=${t}refpoints_in_start.pdb >> $logfile
    egrep "^CRYST|^ATOM|^HETAT|^SSBO|^LINK" ${t}refpoints_in_start.pdb |\
    awk '{print substr($0,1,80)}' >! ${t}refpoints.pdb
    rm -f ${t}ref.rst7 >& /dev/null
#    cpptraj -p ${t}xtal.prmtop -y ${t}refpoints.pdb -x ${t}ref.rst7 >& ${t}refpoints_gen.log
cpptraj -p ${t}xtal.prmtop << EOF >&! ${t}refpoints_gen.log
trajin ${t}refpoints.pdb 1 1
outtraj ${t}ref.rst7
EOF
    if( $status ) then
        set BAD = "refpoints_gen failed"
        goto exit
    endif

#    cpptraj -p ${t}xtal.prmtop -y ${t}ref.rst7 -x ${t}test.pdb

#   make sure it has cell in there
#   ChBox -c ${t}ref.crd -o ${t}ref.crd -X $CELL[1] -Y $CELL[2] -Z $CELL[3] \
#     -al $CELL[4] -bt $CELL[5] -gm $CELL[6] 
endif

if(! -e ${t}ref.rst7 && -e ${t}start.rst7 ) then
    echo "using starting structure as restraint reference"
    cp -p ${t}start.rst7 ${t}ref.rst7
endif

# given rst7 name, even though it has no velocities, because otherwise cell gets messed up
ln -sf ${t}ref.rst7 ${t}ref.crd
ln -sf ${t}start.rst7 ${t}start.crd

# might as well do this now?
cp ${t}start.crd ${outprefix}start.crd
cp ${t}ref.crd ${outprefix}ref.crd
cp ${t}xtal.prmtop ${outprefix}xtal.prmtop
if(-e ${t}padded.parm7) cp ${t}padded.parm7 ${outprefix}padded.parm7






# extract reference atoms, for reference
#ln -sf ${t}ref.crd ${t}ref.rst7
awk -v stage=ref '{gsub("tleaped",stage);print}' ${t}cpptraj_stage.in |\
cpptraj >> $logfile
egrep "^SSBOND|^LINK" ${t}orig.pdb >! ${t}ref_orignames.pdb
# take coordinates only, using names from starting point
awk '/^ATOM|^HETAT/{print $0,"ORIG"}' orignames.pdb |\
cat - ${t}ref.pdb |\
awk '$NF=="ORIG"{++o;pre[o]=substr($0,1,30);post[o]=substr($0,55,length($0)-55-4);next}\
  ! /^ATOM|^HETAT/{print;next}\
      {++n;\
      printf("%s%s%s    %d\n",pre[n],substr($0,31,24),post[n],n)}' |\
cat >> ${t}ref_orignames.pdb

echo "ref vs start:"
awk 'substr($0,77,2)!=" H"' ${t}ref_orignames.pdb ${t}start_orignames.pdb |\
  rmsd | grep -v Bfac
filter_pdb.awk -v only=protein -v skip=H ${t}ref_orignames.pdb ${t}start_orignames.pdb |\
    rmsd | awk '/MAXD.all/{print $0,"protein"}'










# now that tleap has determined order, extract residue ranges
awk '/^ATOM|^HETAT/{print $NF}' ${t}start_orignames.pdb |\
 sort -u | sort -g |\
 awk 'NR==1{s=e=$1;next} $1==e+1{e=$1;next} {print s"-"e;s=e=$1} END{print s"-"e}' |\
 sort -u | sort -g >! ${t}ranges.txt 
set ranges = `cat ${t}ranges.txt `
set all_range = `echo $ranges | awk '{gsub(" ",",");print}' `

# residue number of last protein atom    
egrep "^ATOM|^HETAT" ${t}start_orignames.pdb |\
 filter_pdb.awk -v only=protein,atoms |\
 awk '/^ATOM|^HETAT/{print $NF}' | sort -u | sort -g |\
 awk 'NR==1{s=e=$1;next} $1==e+1{e=$1;next} {print s"-"e;s=e=$1} END{print s"-"e}' |\
 sort -u | sort -g >! ${t}ranges.txt 
set ranges = `cat ${t}ranges.txt `
set protein_range = `echo $ranges | awk '{gsub(" ",",");print}' `

if(-e "$refpointspdb") then
  combine_pdbs_runme.com orignames.pdb saveBfac=1 $refpointspdb outfile=${t}restme.pdb >> $logfile
  # rmsd ${t}restme.pdb $refpointspdb

  # get residue ranges
  awk '/^ATOM|^HETAT/{print $NF}' ${t}restme.pdb |\
   sort -u | sort -g |\
   awk 'NR==1{s=e=$1;next} $1==e+1{e=$1;next} {print s"-"e;s=e=$1} END{print s"-"e}' |\
   sort -u | sort -g >! ${t}ranges.txt 
  set ranges = `cat ${t}ranges.txt `
  set refpoint_range = `echo $ranges | awk '{gsub(" ",",");print}' `
  
  if(! -e "$restraint_file") then
     # use B factors in reference points PDB as restraint weights
#     awk '/^ATOM|^HETAT/{print substr($0,12,5),$NF,substr($0,61,6)}' ${t}restme.pdb |\
#     cat >! ${outprefix}restraint_list.txt
#     set restraint_file = ${outprefix}restraint_list.txt
     set restraint_file = $refpointspdb
  endif
endif


if("$restraint_range" == "protein") then
   set restraint_range = "$protein_range"
endif
if("$restraint_range" == "all") then
   set restraint_range = "$all_range"
endif
if("$restraint_range" == "refpoint") then
   set restraint_range = "$refpoint_range"
endif





# set up restraints
if(! -e "$restraint_file") then
    echo "using single restraint weight of $restraint_wt on $restrainedatoms atoms in residues $restraint_range"
    set align_mask = ":${restraint_range} & ${restrainedatoms}"
    set align_mask = `echo $align_mask | awk '{gsub("! ","!");print}'`
else
    echo "building alignment mask..."
    awk '/^ATOM|^HETAT/{print $0,++n}' ${t}start_orignames.pdb >! ${t}atomnums.pdb
    combine_pdbs_runme.com $restraint_file ${t}atomnums.pdb savesuff=1 outfile=${t}new.pdb >> /dev/null
    awk '/^ATOM|^HETAT/{print $NF}' ${t}new.pdb >! alignment_atnums.txt
    cat alignment_atnums.txt |\
    awk 'NR==1{s=e=$1;next}\
          $1==e+1{e=$1;next} \
          {print s"-"e;s=e=$1}\
          END{print s"-"e}' |\
    awk -F "-" '$1==$2{print $1;next} {print}' >! align_ranges.txt 
    set align_ranges = `cat align_ranges.txt `
    set align_mask = `echo $align_ranges | awk '{gsub(" ",",");print "@" $0}'`
endif


set op = "$outprefix"

echo "writing input files..."
set timesteps = 100
set ntwr      = `echo 0.2 $dt | awk '{print int(($1*1e-9)/($2*1e-12))}'`
set ntwr      = 1
set ntpr      = `echo $timesteps 100 $ntwr 100 | awk '{ts=int($1/$2);nt=int($3/$4)} nt<ts{ts=nt} {print ts}'`
set ntpr = 1

if( $debug ) set ntwr = $ntpr
if( $debug ) set ntwx = $ntwr

cat << EOF >! ${t}Cpu.in
Minimize
 &cntrl
  imin=1,
  ntx=1,
  irest=0,
  ntf=${ntf},
  ntc=${ntc},
  maxcyc=${timesteps},
  ntmin=1,
  ncyc=0,
  ntpr=${ntpr},
  ntwr=${ntwr},
  ntwx=0,
  nsnb=1,
  ntr=1,
  restraintmask=':${restraint_range}${restrainedatoms}',
  restraint_wt=${restraint_wt},
 /
EOF



set timesteps = `echo $min_ns $dt | awk '{print int(($1*1e-9)/($2*1e-12))}'`
#set timesteps = 100
set ntwr      = `echo $timesteps 10 | awk '{print int($1/$2+1)}'`
set ntpr      = `echo $timesteps 100 $ntwr 100 | awk '{ts=int($1/$2);nt=int($3/$4)} nt<ts{ts=nt} {print ts}'`
set ntpr = 10

if( $debug ) set ntwr = $ntpr
if( $debug ) set ntwx = $ntwr

cat << EOF >! ${t}Min.in
Minimize
 &cntrl
  imin=1,
  ntx=1,
  irest=0,
  ntf=${ntf},
  ntc=${ntc},
  maxcyc=${timesteps},
  ncyc=${ncyc},
  ntpr=${ntpr},
  ntwr=${ntwr},
  ntwx=0,
  ntr=1,
  restraintmask=':${restraint_range}${restrainedatoms}',
  restraint_wt=${restraint_wt},
 /
EOF



set sdt       = `echo $dt $cool_slowdown | awk '{print $1/$2}'`
set timesteps = `echo $cool_ns $sdt | awk '{print int(($1*1e-9)/($2*1e-12))}'`
set ntwr      = `echo 0.002 $sdt | awk '{print int(($1*1e-9)/($2*1e-12))}'`
set ntpr      = `echo $timesteps 10 $ntwr 10 | awk '{ts=int($1/$2);nt=int($3/$4)} nt<ts{ts=nt} {print ts}'`
set ntpr = 10

set ntwx = 0
if( $debug ) set ntwr = $ntpr
if( $debug ) set ntwx = $ntwr

cat << EOF >! ${t}Cool.in
Cool
 &cntrl
  imin=0,
  ntx=1,
  irest=0,
  nstlim=${timesteps},
  dt=$sdt,
  ntf=2,
  ntc=2,
  tempi=0.0,
  temp0=0.0,
  ntpr=${ntpr},
  ntwx=${ntwx},
  ntwr=${ntwr},
  cut=$cut,
  ${ntb},
  !ntb=2,ntp=1,taup=99999999999,
  ntt=3,
  gamma_ln=1000.0,
  !ntt=2,vrand=${ntpr},
  nmropt=1,
  nsnb=1,
  ig=-1,
  restraintmask=':${restraint_range}${restrainedatoms}',
  restraint_wt=${restraint_wt},
  ntr=1 /
&wt type='TEMP0', istep1=0, istep2=${timesteps}, value1=0.0, value2=1.0 /
&wt type='END' /
EOF




set sdt       = `echo $dt $heat_slowdown | awk '{print $1/$2}'`
set timesteps = `echo $heat_ns $sdt | awk '{print int(($1*1e-9)/($2*1e-12))}'`
set tenth     = ( $timesteps / 10 )
set ntwr      = `echo 0.02 $sdt | awk '{print int(($1*1e-9)/($2*1e-12))}'`
set ntpr      = `echo $timesteps 100 $ntwr 100 | awk '{ts=int($1/$2);nt=int($3/$4)} nt<ts{ts=nt} {print ts}'`
@ step2     = ( $tenth )
@ step3     = ( $step2 + 1 )
@ step4     = ( $timesteps - $tenth )
@ step5     = ( $step4 + 1 )

set ntwx = 0
if( $debug ) set ntwr = $ntpr
if( $debug ) set ntwx = $ntwr

cat << EOF >! ${t}Heat.in
Heat
 &cntrl
  imin=0,
  ntx=5,
  irest=0,
  nstlim=${timesteps},
  dt=$sdt,
  ntf=2,
  ntc=2,
  tempi=0.0,
  temp0=${temperature},
  ntpr=${ntpr},
  ntwx=${ntwx},
  ntwr=${ntwr},
  cut=$cut,
  ${ntb},
  !ntb=2,ntp=1,taup=99999999999,
  ntt=3,
  gamma_ln=2.0,
  !ntt=2,vrand=10,
  ig=-1,
  nmropt=1,
  ntr=1,
  restraintmask=':${restraint_range}${restrainedatoms}',
  restraint_wt=${restraint_wt},
  /
&wt type='TEMP0', istep1=0, istep2=${step2}, value1=1.0, value2=10.0 /
&wt type='TEMP0', istep1=${step3}, istep2=${step4}, value1=10.0, value2=${temperature} /
&wt type='TEMP0', istep1=${step5}, istep2=${timesteps}, value1=${temperature}, value2=${temperature} /
&wt type='END' /
EOF


# REMEMBER: DISANG must come after &wt
cat << EOF >! HeatOmega.in
Heat
 &cntrl
  imin=0,
  ntx=5,
  irest=0,
  nstlim=${timesteps},
  dt=$sdt,
  ntf=2,
  ntc=2,
  tempi=0.0,
  temp0=0.0,
  ntpr=${ntpr},
  ntwx=${ntwx},
  ntwr=${ntwr},
  cut=$cut,
  ${ntb},
  !ntb=2,ntp=1,taup=99999999999,
  ntt=3,
  gamma_ln=2.0,
  !ntt=2,vrand=10,
  ig=-1,
  nmropt=1,
  ntr=1,
  restraintmask=':${restraint_range}${restrainedatoms}',
  restraint_wt=${restraint_wt},
  /
&wt type='TEMP0', istep1=0, istep2=${step2}, value1=1.0, value2=10.0 /
&wt type='TEMP0', istep1=${step3}, istep2=${step4}, value1=10.0, value2=${temperature} /
&wt type='TEMP0', istep1=${step5}, istep2=${timesteps}, value1=${temperature}, value2=${temperature} /
&wt type='END' /
DISANG=chir_omega.rst
 &dummy  i=1, 
 /
EOF



set sdt       = `echo $dt $equi_slowdown | awk '{print $1/$2}'`
set timesteps = `echo $equi_ns $sdt | awk '{print int(($1*1e-9)/($2*1e-12))}'`
#set ntwx      = `echo $timesteps  10 | awk '{print int($1/$2)}'`
set ntwx      = `echo 0.02 $sdt | awk '{print int(($1*1e-9)/($2*1e-12))}'`
set ntwr      = `echo 0.02 $sdt | awk '{print int(($1*1e-9)/($2*1e-12))}'`
set ntpr      = `echo $timesteps 10 $ntwr 10 | awk '{ts=int($1/$2);nt=int($3/$4)} nt<ts{ts=nt} {print ts}'`

set ntpr = `echo $ntwx $ntpr | awk '$2>$1{$2=$1} {print $2}'`
set ntpr = `echo $ntwr $ntpr | awk '$2>$1{$2=$1} {print $2}'`

cat << EOF >! ${t}Equi.in
Equilibrate
 &cntrl
  imin=0,
  ntx=5,
  irest=1,
  nstlim=${timesteps},
  dt=$sdt,
  ntf=2,
  ntc=2,
  temp0=${temperature},
  ntpr=${ntpr},
  ntwx=${ntwx},
  ntwr=${ntwr},
  cut=$cut,
  ${ntb},
  ntt=3,
  gamma_ln=${gamma_ln},
  ig=-1,
  ntr=1,
  restraintmask=':${restraint_range}${restrainedatoms}',
  restraint_wt=${restraint_wt},
 /
EOF


set half     = ( $timesteps / 2 )

# this does not seem to work, weights dont change
cat << EOF >! Invert.in
Fix wrong chiral and omega
 &cntrl
  imin=0,
  ntx=5,
  irest=1,
  nstlim=${timesteps},
  dt=0.0001,
  ntf=2,
  ntc=2,
  temp0=${temperature},
  ntpr=${ntpr},
  ntwx=${ntwx},
  ntwr=${ntwr},
  cut=$cut,
  ${ntb},
  ntt=3,
  gamma_ln=${gamma_ln},
  ig=-1,
  restraintmask=':${restraint_range}${restrainedatoms}',
  restraint_wt=${restraint_wt},
  nmropt=1,
  ntr=1 /
&wt type='REST', istep1=0, istep2=${half}, value1=0.0, value2=1.0 /
&wt type='REST', istep1=${half}, istep2=${timesteps}, value1=1.0, value2=0 /
&wt type='END' /
DISANG=chir_omega.rst
 &dummy  i=1, 
 /
EOF

set timesteps = `echo $prod_ns $dt | awk '{print int(($1*1e-9)/($2*1e-12))}'`
set ntwx      = `echo 0.02 $dt | awk '{print int(($1*1e-9)/($2*1e-12))}'`
set ntpr      = `echo $timesteps 10 | awk '{ts=int($1/$2)} {print ts}'`

set ntpr = `echo $ntwx $ntpr | awk '$2>$1{$2=$1} {print $2}'`
set ntpr = `echo $ntwr $ntpr | awk '$2>$1{$2=$1} {print $2}'`

cat << EOF >! ${t}Prod.in
Production
 &cntrl
  imin=0,
  ntx=5,
  irest=1,
  nstlim=${timesteps},
  dt=$dt,
  ntf=2,
  ntc=2,
  temp0=${temperature},
  ntpr=${ntpr},
  ntwx=${ntwx},
  ntwr=${ntwx},
  cut=$cut,
  ${ntb},
  ntt=3,
  gamma_ln=${gamma_ln},
  ig=-1,
  ntr=1,
  restraintmask=':${restraint_range}${restrainedatoms}',
  restraint_wt=${restraint_wt},
 /
EOF



echo "making chirality and peptide omega restraints"
echo | cpptraj -p ${t}xtal.prmtop -y ${t}start.rst7 -x ${t}cpptraj.pdb >> $logfile

convert_pdb.awk -v renumber=ordinal,w8 -v CHAIN=" " -v only=protein,atoms ${t}cpptraj.pdb |\
  awk '{post=substr($0,12);\
  printf("ATOM %76d%s\n",++n,post)}' >! ${t}makeCR.pdb

makeCHIR_RST ${t}makeCR.pdb chir_omega0.rst

echo "adjusting chiral/omega weights in chir_omega.rst : $chiral_weight $omega_weight"
echo $chiral_weight $omega_weight |\
cat - chir_omega0.rst |\
awk 'NR==1{cw=$1;ow=$2;next}\
  /chirality/{type="chiral"}\
  /trans-omega/{type="omega"}\
  ! / rk2 /{print;next}\
  type=="chiral"{print "   r1=50., r2=60.,  r3=80.,  r4=90., rk2 ="cw", rk3="cw",  &end"}\
  type=="omega" {print "   r1=134., r2=135., r3=225., r4=226., rk2 ="ow", rk3="ow",  &end"}' |\
cat >! chir_omega.rst

cat << EOF >! omegafix_stub.in
  nmropt=1, /
 &wt type='END'  /
DISANG=chir_omega.rst
 &dummy  i=1, 
EOF

if ( $restrain_omega ) then
  echo "applying chiral and omega restraints in chir_omega.rst"
  foreach Stage ( Cpu Min Cool Heat Equi )
    echo -n "$Stage  "
    cp ${t}${Stage}.in ${t}${Stage}_old.in
    set hasnmr = `grep ' nmropt=1' ${t}${Stage}.in | wc -l`
    if( ! $hasnmr ) then
      echo "adding nmropt=1"
      cat ${t}${Stage}.in |\
      awk '{print} /gamma_ln=/{print "  nmropt=1,"}' |\
      cat >! ${t}.in
      mv ${t}.in ${t}${Stage}.in 
    endif
    cat ${t}${Stage}.in >! ${t}.in
    set haswt = `egrep '^&wt ' ${t}${Stage}.in | wc -l`
    if( ! $haswt ) then
      grep "wt type" omegafix_stub.in >> ${t}.in
    endif
    egrep "DISA|dummy" omegafix_stub.in >> ${t}.in
    echo '  /' >> ${t}.in
#xxdiff ${t}${Stage}_old.in ${t}.in
    mv ${t}.in ${t}${Stage}.in
  end
endif

if(-e "$restraint_file") then
 echo "applying $restraint_mult x $pdbscale x restraints from $restraint_file ..."
 foreach Stage ( Cpu Min Cool Heat Equi Prod )
    if("$Stage" == "Cpu") rm -f ${outprefix}restraint_suffix.in
    echo -n "$Stage  "
    cp ${t}${Stage}.in ${t}${Stage}0.in
    if(-e ${outprefix}restraint_suffix.in) then
      egrep -v "restraint[_m]" ${t}${Stage}0.in >! ${t}${Stage}.in
      cat ${outprefix}restraint_suffix.in >> ${t}${Stage}.in
      echo "copied"
    else
      restraintlist2amber.com \
        list=$restraint_file \
        orignames=orignames.pdb \
        pdbscale=$pdbscale \
        scale=$restraint_mult restraint_minwt=0.001 \
        ${t}${Stage}0.in newinfile=${t}${Stage}.in |\
           tee ${tempfile}_rl2a_${Stage}.log | grep bins
    endif
  end
endif


cat << EOF >! netfrc0_stub.in
 &ewald 
   netfrc=0,
 /
EOF

if ( $netfrc == 0 ) then
    echo "applying netfrc=0 to Equi and Prod"
    foreach Stage ( Equi Prod )  
        cat ${t}${Stage}.in |\
        awk -v netfrc=$netfrc '$1~/^&/{section=substr($1,2)}\
          NF==1 && $1=="/" && section=="cntrl"{\
          print prev,"/";\
          print " &ewald";\
          print "  netfrc=" netfrc ",";}\
         {prev=$0;print}' |\
        cat >! ${t}.in
        if( $debug ) diff ${t}${Stage}.in ${t}.in
        mv ${t}.in ${t}${Stage}.in
    end
endif



if(! $?MSANDERHOME) goto minimize
# create stuff for X-ray term in msander





minimize:
set laStage = start
foreach Stage ( $Stages )

  if( ! -e ${t}${Stage}.in && "$Stage" =~ *Min* && "$Stage" !~ Min*) then
      echo "copying Min.in -> ${Stage}.in"
     cp ${t}Min.in ${t}${Stage}.in
  endif

  if(! -e ${t}${Stage}.rst7 && -e ${t}${Stage}.crd) then
    ln -sf ${t}${Stage}.crd ${t}${Stage}.rst7
  endif
  if(! -e ${t}${laStage}.rst7 && -e ${t}${laStage}.crd) then
    ln -sf ${t}${laStage}.crd ${t}${laStage}.rst7
  endif

  # tempfiles are useless on the cluster
  foreach file ( ${Stage}.in ref.crd ${laStage}.rst7 xtal.prmtop )
    cp ${t}$file $file
  end

  set pmemdx = "$pmemd"
  if("$Stage" == "Heat" ) set pmemdx = "$pmemin"
  if("$Stage" == "Cool" ) set pmemdx = "$pmemin"
  if("$Stage" == "Min" ) set pmemdx = "$pmemin"
  if("$Stage" == "Cpu" ) set pmemdx = "$sander"
try2:
  echo "running $laStage -> $Stage"
  rm -f ${t}${Stage}.rst7
  $pmemdx -O -i ${Stage}.in -o ${t}${Stage}.out \
   -p xtal.prmtop \
   -c ${laStage}.rst7 \
   -ref ref.crd \
   -r ${t}${Stage}.rst7 \
   -x ${t}${Stage}.nc \
   -inf ${t}${Stage}.mdinfo
  set amber_status = $status

  if(! -e ${t}${Stage}.rst7 ) then
      echo "rst7 file missing, did that not work? ..."
      ls -lrt ${t}* > /dev/null
      ls -l ${t}${Stage}.rst7
      if(-e ${t}${Stage}.rst7 ) then
          echo "oh, yes it did."
      endif
  endif
  echo list | cpptraj -p ${t}xtal.prmtop -y ${t}${Stage}.rst7 >&! check1.log
  if( $status ) then
      echo "rst7 file unreadable, did that not work? ..."
      ls -lrt ${t}* > /dev/null
      ls -l ${t}${Stage}.rst7
      cat ${t}${Stage}.rst7 > /dev/null
      echo list | cpptraj -p ${t}xtal.prmtop -y ${t}${Stage}.rst7 >&! check2.log
      if( ! $status ) then
          echo "oh, yes it did."
      endif
  endif
  if( "$pmemdx" != "sander" && ( $amber_status || ! -e ${t}${Stage}.rst7 ) && ( $Stage =~ Cool* || $Stage =~ Min*  || $Stage =~ Cpu* ) ) then
      echo "$pmemdx failed at $Stage"
      cp -p ${t}${Stage}.in ${t}${Stage}.in.failed
      cp -p ${t}${Stage}.out ${t}${Stage}.out.failed
      echo "trying sander with dt=0.0001"
      set pmemdx = sander
      cat ${t}${Stage}.in |\
      awk '/dt=/{$0="  dt=0.0001,"}\
        /nstlim=/{$0="  nstlim=1000,"}\
        /ntwx=/{print "  ntwr=10,";$0= "  ntwx=0,"}\
        /ntpr=/{$0="  ntpr=10,"}\
        /ntwr=/{$0="  ntwr=10,"}\
        /^ *ntb=2,ntp=1/{active=1}\
        /ntb=2,ntp=4/{$0="  !" $0}\
        /^ *\!ntb=2,ntp=1,taup=9999/{if(active)next;$0="  " substr($0,index($0,$1)+1)}\
        {print}' >! ${t}.x
      mv ${t}.x ${t}${Stage}.in
      goto try2
  endif

  if(! -e ${t}${Stage}.rst7) then
      set BAD = "$pmemdx failed at $Stage "
      # keep going to do all the copying
  endif
  
  if(-e ${t}${Stage}.rst7) then

    # now quick check of geometry
    rm -f chircheck.txt geocheck.txt omega.txt
    cpptraj -p ${t}xtal.prmtop -y ${t}${Stage}.rst7 << EOF >&! checks.log
    checkchirality chir out chircheck.txt
    strip :WAT,HOH@Y1,EPW
    check reportfile geocheck.txt
    multidihedral omega omega out omega.txt range360
EOF
    set ninv = `awk '$2!=1 && $1+0>0' chircheck.txt | wc -l`
    set worstomega = `tail -n 1 omega.txt | awk '{for(i=2;i<=NF;++i)print int(sqrt(($i-180)^2))}' | sort -gr | head -n 1`
    set ncis = `tail -n 1 omega.txt | awk '{for(i=2;i<=NF;++i)if(sqrt(($i-180)^2)>90) print i}' | wc -l`
    set geoproblems = `cat geocheck.txt | wc -l`
    echo "$ninv inverted chiral centers, $ncis cis peptides ( $worstomega deg) and $geoproblems geometry problems"

    echo "removing any rigid-body motion"
    rm -f rmsd.txt vecsout.txt >& /dev/null
    cpptraj -p xtal.prmtop -y ${t}${Stage}.rst7 -c ${t}ref.crd << EOF >! align_${Stage}.log
    rmsd rmsd reference norotate "$align_mask" out rmsd.txt savevectors combined vecsout vecsout.txt
    trajout aligned.rst7
EOF
    cat rmsd.txt vecsout.txt >> align_${Stage}.log
    set drift = `tail -n 1 vecsout.txt | awk '{print sqrt($2*$2+$3*$3+$4*$4)}'`
    cp aligned.rst7 ${t}${Stage}.rst7
    echo "removed $drift A shift"


    awk -v stage=${Stage} '{gsub("tleaped",stage);print}' ${t}cpptraj_stage.in |\
    cpptraj >> $logfile

    egrep "^SSBOND|^LINK|^CRYST" ${t}start_orignames.pdb >! ${t}${Stage}_orignames.pdb
    # take coordinates only, using names from starting point
    awk '/^ATOM|^HETAT/{print $0,"ORIG"}' ${t}start_orignames.pdb |\
    cat - ${t}${Stage}.pdb |\
    awk '$NF=="ORIG"{++o;pre[o]=substr($0,1,30);post[o]=substr($0,55,length($0)-55-4);next}\
      ! /^ATOM|^HETAT/{print;next}\
         {++n;\
          printf("%s%s%s    %d\n",pre[n],substr($0,31,24),post[n],n)}' |\
    cat >> ${t}${Stage}_orignames.pdb

    awk 'substr($0,77,2)!~/ H|XP/' ${t}${laStage}_orignames.pdb ${t}${Stage}_orignames.pdb |\
     rmsd | grep -v Bfac
    filter_pdb.awk -v only=protein -v skip=H ${t}${laStage}_orignames.pdb ${t}${Stage}_orignames.pdb |\
       rmsd | awk '/MAXD.all/{print $0,"protein"}'

    gemmi contact -d 1.2 --sort ${t}${Stage}_orignames.pdb >! ${t}bad_contacts.txt
    set test = `cat ${t}bad_contacts.txt | wc -l`
    set badclash = `head -n 1 ${t}bad_contacts.txt`
    echo "$test non-bond contacts < 1.2A"
    if( $test > 0 ) then
        echo "worst: $badclash"
    endif
    if( $test > 0 && ! ( $ignore_clash || $Stage =~ Cpu* || $Stage =~ Min* ) ) then
       set BAD = "bad clash: $badclash"
       goto exit
    endif

    filter_pdb.awk -v only=protein ${t}${Stage}_orignames.pdb >! ${t}geotest.pdb
    gemmi rmsz --cutoff=6 ${t}geotest.pdb >! ${t}bad_geo.txt
    set badomegas = `egrep "torsion CA-C-N-CA:" ${t}bad_geo.txt | wc -l`
    #echo "$badomegas peptide omega outliers"
    set wrongomegas = `egrep "torsion CA-C-N-CA:" ${t}bad_geo.txt | awk -F "=" '$2>(90./5)'| wc -l`
    set worstomega = `egrep "torsion CA-C-N-CA:" ${t}bad_geo.txt | head -n 1 | awk '{print "worst:",$0}'`
    echo "$badomegas peptide omega outliers $worstomega"
    set wrongchiral = `awk '/wrong chirality:/{print $3}' ${t}bad_geo.txt`
    if("$wrongchiral" == "") set wrongchiral = "unknown"
    echo "$wrongchiral inverted chirals"
    if( "$wrongomegas" != "0" || "$wrongchiral" != "0" ) then
       set badgeo = `egrep "torsion CA-C-N-CA:|chiral" ${t}bad_geo.txt | head -n 1`
       set BAD = "bad geometry: $badgeo"
       goto exit
    endif

#    wrap_into_cell.com ${t}${Stage}_orignames.pdb outfile=${t}wrapped.pdb >> $logfile
    convert_pdb.awk \
       -v append=ordresnum ${t}${Stage}_orignames.pdb >! ${outprefix}${Stage}_orignames.pdb
    cp ${t}${Stage}.rst7 ${outprefix}${Stage}.rst7
  endif

  cp -p ${t}start_orignames.pdb ${outprefix}start_orignames.pdb
  cp -p ${t}${Stage}.in ${Stage}.in
  cp -p ${t}${Stage}.out ${outprefix}${Stage}.out
  #cp -p ${t}start.crd ${outprefix}start.crd
  #cp -p ${t}ref.crd ${outprefix}ref.crd
  if(-e ${t}${Stage}.nc) mv ${t}${Stage}.nc ${outprefix}${Stage}.nc

  cat ${outprefix}${Stage}.out |\
  awk '/  FINAL RESULTS/{++p;next}\
     / A V E R A G E S /{++p;next}\
     / F L U C T U A T /{p=0;next}\
     p && NF>1{print}\
     /EAMBER|---------------/{p=0}' |\
    tee ${t}junk.txt

  set worstatom = `awk '/NUMBER/{getline;print $NF}' ${t}junk.txt`
  echo $worstatom |\
  cat - ${outprefix}${Stage}_orignames.pdb |\
  awk 'NR==1{bad=$1;next}\
     ! /^ATOM|^HETAT/{next}\
      {++n;a=substr($0,1,13);gsub("[^0-9]","",a)}\
      a==bad || n==bad{print;exit}'

  filter_pdb.awk -v only=water -v skip=H \
     ${outprefix}${laStage}_orignames.pdb ${outprefix}${Stage}_orignames.pdb |\
   rmsd -v debug=1 |\
   awk '/moved/{print substr($0,11,1),substr($0,12,4)+0,substr($0,25,10)}' |\
   cat >! ${outprefix}${Stage}_water_wander.txt
  filter_pdb.awk -v only=protein -v skip=H \
     ${outprefix}${laStage}_orignames.pdb ${outprefix}${Stage}_orignames.pdb |\
  rmsd -v debug=1 |\
  awk '/moved/{dx=substr($0,25,10);\
     rn=substr($0,12,4);\
     c=substr($0,11,1);\
     print rn-offset,dx}\
     /OXT/{offset=rn}' |\
   cat >! ${outprefix}${Stage}_protein_wander.txt

  if("$Stage" !~ *Min || "$Stage" == "Min") then
     set laStage = $Stage
     #echo "laStage = $laStage"
  endif
  if("$Stage" == "Prod") set didProd

  if( $amber_status ) then
    set BAD = "non-zero exit status from $pmemdx"
    goto exit
  endif

  if($?BAD) break

end

# make the solvent map?
if(-e ${outprefix}Prod.nc && $?didProd ) then
#    solmapme2.com ${outprefix}Prod.nc
endif

exit:

if("$tempfile" == "") set  tempfile = "./"
set tempdir = `dirname $tempfile`
if(! $debug && ! ( "$tempdir" == "." || "$tempdir" == "" ) ) then
    rm -f ${tempfile}*
endif

if($?BAD) then
    echo "ERROR: $BAD"
    exit 9
endif

exit

