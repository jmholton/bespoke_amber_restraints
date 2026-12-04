#! /bin/tcsh -f
#
#  halfrho from the Euler-characteristic peak law, with the effective resolution of the map coefficients
#
#  A sigma-scaled map of smooth Gaussian noise has, above u = rho/sigma, an expected number of peaks
#    N(u) = 0.562 * V_asu / d_eff^3 * (u^2 - 1) * exp(-u^2/2)
#  and P(at least one) = 1 - exp(-N).  d_eff is a property of the map coefficients, not of the data
#  resolution:  d_eff = det(5 M)^(-1/6),  M = sum(w s s^T) / sum(w),  w = |F|^2 (after any fft B)
#  (untangle paper, Eqs S3/S4; 0.562 = 2 pi / 5^1.5).  For the pipeline's fofc map (reference - ensemble
#  Fcalc) w is dominated by the model-phase error, not SIGF: on 1aho d_eff = 1.45 A against 0.97 A data,
#  so halfrho = 4.75 sigma, where the Gaussian count of independent 0.9 A voxels (halfrho=auto) gives 3.97.
#  M must be summed over every symmetry mate (here: CAD expansion to P1); the ASU alone gives false off-diagonal
#  terms and an inflated d_eff (1.75 A on 1aho).
#
#  prints:  d_eff  halfrho  N_resels      (halfrho = the u where P(at least one peak in the ASU) = P)
#
#  usage: euler_halfrho.com coefs.mtz [label=DELFWT] [fft_B=0] [reso=0] [P=0.5]
#
set mtzfile = ""
set label = DELFWT
set fft_B = 0
set reso = 0
set P = 0.5
set tempfile = /dev/shm/${USER}/temp_euler_$$_
set debug = 0

foreach Arg ( $* )
    set Key = `echo $Arg | awk -F "=" '{print $1}'`
    set Val = `echo $Arg | awk '{print substr($0,index($0,"=")+1)}'`
    if( "$Arg" =~ *.mtz && "$Key" == "$Arg" ) set mtzfile = "$Arg"
    if( "$Key" == "label" ) set label = "$Val"
    if( "$Key" == "fft_B" || "$Key" == "fft_b" ) set fft_B = "$Val"
    if( "$Key" == "reso" ) set reso = "$Val"
    if( "$Key" == "P" || "$Key" == "p" ) set P = "$Val"
    if( "$Key" == "tempfile" ) set tempfile = "$Val"
    if( "$Key" == "debug" ) set debug = "$Val"
end
if(! -e "$mtzfile") then
    echo "usage: $0 coefs.mtz [label=DELFWT] [fft_B=0] [reso=0] [P=0.5]"
    exit 9
endif
set t = "$tempfile"
mkdir -p `dirname $t`

# cell volume and symmetry from the header
echo head | mtzdump hklin $mtzfile >! ${t}head.txt
set CELL = `awk '/Cell Dimensions/{getline;getline;print;exit}' ${t}head.txt`
set SGnum = `awk '/Space group =/{gsub("[()]","");print $NF+0;exit}' ${t}head.txt`
set nsymops = `awk -v n=$SGnum '$1==n{print $2;exit}' ${CLIBD}/symop.lib`
if( "$nsymops" == "" || "$CELL" == "" ) then
    echo "ERROR: cannot read cell/symmetry of $mtzfile"
    exit 9
endif

# the weight tensor needs every symmetry mate (h and -h weigh the same, so the P1 hemisphere is enough)
cad hklin1 $mtzfile hklout ${t}p1.mtz << EOF >&! ${t}cad.log
labin file 1 E1=$label
outlim spacegroup P1
EOF
if( $status || ! -e ${t}p1.mtz ) then
    echo "ERROR: cad P1 expansion of $label in $mtzfile failed"
    exit 9
endif
mtzdump hklin ${t}p1.mtz << EOF >&! ${t}dump.txt
nref -1
EOF

# M in index space: M_h = sum(w h h^T)/sum(w); in A^-2 det(M) = det(M_h) det(A*)^2 = det(M_h)/V^2
cat ${t}dump.txt |\
awk -v cell="$CELL" -v B=$fft_B -v reso=$reso -v nsym=$nsymops -v P=$P '\
  BEGIN{split(cell,c," "); s=atan2(1,1)/45; ca=cos(s*c[4]); cb=cos(s*c[5]); cg=cos(s*c[6]);\
    V=c[1]*c[2]*c[3]*sqrt(1+2*ca*cb*cg-ca*ca-cb*cb-cg*cg);\
    # reciprocal metric tensor for s^2 = h G* h\
    sa=sin(s*c[4]); sb=sin(s*c[5]); sg=sin(s*c[6]);\
    g11=(c[2]*c[3]*sa/V)^2; g22=(c[1]*c[3]*sb/V)^2; g33=(c[1]*c[2]*sg/V)^2;\
    g12=c[1]*c[2]*c[3]^2*(ca*cb-cg)/V^2; g13=c[1]*c[2]^2*c[3]*(cg*ca-cb)/V^2; g23=c[1]^2*c[2]*c[3]*(cb*cg-ca)/V^2}\
  NF==4 && $1==int($1) && $2==int($2) && $3==int($3) && $4+0==$4 && $4>0{\
    h=$1;k=$2;l=$3; s2=g11*h*h+g22*k*k+g33*l*l+2*(g12*h*k+g13*h*l+g23*k*l);\
    if(s2<=0) next; if(reso>0 && s2>1/reso^2) next;\
    w=($4*exp(-B*s2/4))^2; ++n; W+=w;\
    m11+=w*h*h; m22+=w*k*k; m33+=w*l*l; m12+=w*h*k; m13+=w*h*l; m23+=w*k*l}\
  END{ if(W<=0){print "ERROR: no reflections"; exit 9}\
    m11/=W; m22/=W; m33/=W; m12/=W; m13/=W; m23/=W;\
    det=m11*(m22*m33-m23*m23)-m12*(m12*m33-m23*m13)+m13*(m12*m23-m22*m13);\
    detM=det/V^2; deff=(125*detM)^(-1/6);\
    R=0.562*V/nsym/deff^3;\
    target=-log(1-P);\
    # N(u) falls monotonically above u=sqrt(3): bisect for N(u) = -ln(1-P)\
    lo=sqrt(3); hi=40;\
    for(i=0;i<200;++i){u=(lo+hi)/2; N=R*(u*u-1)*exp(-u*u/2); if(N>target) lo=u; else hi=u}\
    if(R*2*exp(-1.5) < target) u=sqrt(3);\
    printf("%.4f %.4f %.1f\n",deff,u,R)}' |\
cat >! ${t}result.txt
set result = `cat ${t}result.txt`
if( "$result" !~ [0-9]*" "[0-9]*" "[0-9]* ) then
    echo "ERROR: $result"
    exit 9
endif
echo $result
if( ! $debug ) rm -f ${t}head.txt ${t}cad.log ${t}p1.mtz ${t}dump.txt ${t}result.txt
exit
