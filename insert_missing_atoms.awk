#! /bin/awk -f
#
#  insert_missing_atoms.awk template.pdb extra.pdb > union.pdb
#
#  Print template.pdb unchanged, plus every ATOM/HETATM of extra.pdb whose identity (atom name, altloc,
#  residue name, chain, residue number, insertion code: columns 13-27) is not already in template.pdb.
#  Each such atom goes right after the last template atom of its residue (chain, residue number, insertion
#  code: columns 22-27), in extra.pdb's order; atoms of residues the template does not have at all go at the
#  end (before a trailing END).
#
#  Why: combine_pdbs_runme.com and the refpdb= options of expand2supercell_runme.com and
#  reorganize_pdb_runme.com keep only atoms whose name AND altloc appear in the template (refpdb).  A
#  template with fewer altlocs (or fewer atoms) than the model being placed into it silently drops the rest,
#  e.g. a centroid model with A/B for every atom expanded against a full-length model with A/B for a few
#  residues keeps only those few.  Passing  union.pdb  as the template keeps every atom.
#
#  options: -v quiet=1   no count on stderr
#
FNR==1{++file}
file==1{
    line[++n]=$0
    if(/^ATOM|^HETAT/){
        have[substr($0,13,15)]=1
        last[substr($0,22,6)]=n
    }
    if(/^END/) endline=n
    next
}
file==2 && /^ATOM|^HETAT/{
    id=substr($0,13,15)
    if(have[id]) next
    have[id]=1
    res=substr($0,22,6)
    ++added
    if(res in last) after[last[res]]=after[last[res]] $0 "\n"
    else            tail=tail $0 "\n"
}
END{
    for(i=1;i<=n;++i){
        if(i==endline && tail!=""){printf "%s",tail; tail=""}
        print line[i]
        if(i in after) printf "%s",after[i]
    }
    if(tail!="") printf "%s",tail
    if(! quiet) print added+0, "atoms of", ARGV[2], "not in", ARGV[1], "inserted" > "/dev/stderr"
}
