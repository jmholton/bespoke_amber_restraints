#! /bin/awk -f
#
# mdin_edit.awk: edit an AMBER mdin (pmemd/sander input) file by namelist, not by line pattern.
#
#   awk -f mdin_edit.awk [-v set=...] [-v unset=...] [-v disang=FILE|none] [-v groups=0] old.in > new.in
#   awk -f mdin_edit.awk -v get=cntrl:nstlim old.in          (prints the value; "" if absent)
#
#   set="cntrl:nstlim=1000,dt=0.002;ewald:netfrc=0"   replace each key's value, or add the key if missing
#                                                    (a missing namelist is created after &cntrl)
#   unset="cntrl:nmropt,restraintmask"               delete those keys
#   disang=chir_omega.rst   NMR restraints on: nmropt=1 in &cntrl, then after the namelists (and any other &wt
#                           cards)  &wt type='END' /  DISANG=FILE  &dummy i=1, /  and then the group input
#   disang=none             NMR restraint file off: drop DISANG/LISTIN/LISTOUT/DUMPAVE lines and &dummy; drop
#                           &wt type='END' and nmropt too unless other &wt cards (e.g. TEMP0 ramps) remain
#   groups=0                drop the group input (positional restraint cards after the namelists)
#
# Why: the old edits matched one "key=" per line and a terminating "/" on a line of its own.  leap2amber writes
# "  ntr=1, /", so e.g. the DISANG insertion never happened and chiral/omega restraints silently never reached the
# MD.  This parses namelists properly: any number of assignments per line, "/" or "&end" terminators anywhere,
# quoted values with commas, "!" comments, array values (k=1,2,3).  Namelists it changes are written back one
# assignment per line ending with a bare " /"; everything else (title, &wt cards, group input) is passed through.
# Plain POSIX awk (gawk 4.0 / mawk).
#
function trim(s) { sub(/^[ \t]+/, "", s); sub(/[ \t\r]+$/, "", s); return s }
function lc(s) { return tolower(s) }
# split a namelist line body into items; returns 1 if the namelist ended on this line
function parse_body(s, b,    c, i, q, cur, done, rest) {
    cur = ""; q = ""; done = 0
    for (i = 1; i <= length(s); ++i) {
        c = substr(s, i, 1)
        if (q != "") { cur = cur c; if (c == q) q = ""; continue }
        if (c == "'" || c == "\"") { q = c; cur = cur c; continue }
        if (c == "!") { additem(b, cur); cur = ""; addcomment(b, substr(s, i)); break }
        if (c == ",") { additem(b, cur); cur = ""; continue }
        if (c == "/") { additem(b, cur); cur = ""; done = 1; rest = trim(substr(s, i + 1)); break }
        if (c == "&" && lc(substr(s, i, 4)) == "&end") { additem(b, cur); cur = ""; done = 1; rest = trim(substr(s, i + 4)); break }
        cur = cur c
    }
    if (!done) additem(b, cur)
    if (rest != "") tail_after_end = rest
    return done
}
function additem(b, t,    k) {
    t = trim(t); if (t == "") return
    if (index(t, "=") == 0) {            # continuation of an array value: k=1,2,3
        if (nitem[b] > 0 && ikind[b, nitem[b]] == "a") { ival[b, nitem[b]] = ival[b, nitem[b]] "," t; return }
    }
    ++nitem[b]
    if (index(t, "=")) {
        k = lc(trim(substr(t, 1, index(t, "=") - 1)))
        ikind[b, nitem[b]] = "a"; ikey[b, nitem[b]] = k; ival[b, nitem[b]] = trim(substr(t, index(t, "=") + 1))
    } else { ikind[b, nitem[b]] = "c"; ival[b, nitem[b]] = t }
}
function addcomment(b, t) { ++nitem[b]; ikind[b, nitem[b]] = "c"; ival[b, nitem[b]] = trim(t) }
function block_of(name,    b) { for (b = 1; b <= nb; ++b) if (bname[b] == name && !bgone[b]) return b; return 0 }
function setkey(b, k, v,    j, found) {
    for (j = 1; j <= nitem[b]; ++j) if (ikind[b, j] == "a" && ikey[b, j] == k) { ival[b, j] = v; found = 1 }
    if (!found) { ++nitem[b]; ikind[b, nitem[b]] = "a"; ikey[b, nitem[b]] = k; ival[b, nitem[b]] = v }
    bmod[b] = 1
}
function unsetkey(b, k,    j) {
    for (j = 1; j <= nitem[b]; ++j) if (ikind[b, j] == "a" && ikey[b, j] == k) { ikind[b, j] = "x"; bmod[b] = 1 }
}
function getkey(b, k,    j, v) { v = ""; for (j = 1; j <= nitem[b]; ++j) if (ikind[b, j] == "a" && ikey[b, j] == k) v = ival[b, j]; return v }
function print_block(b,    j) {
    if (!bmod[b]) { for (j = bstart[b]; j <= bend[b]; ++j) print L[j]; return }
    print " &" bname[b]
    for (j = 1; j <= nitem[b]; ++j) {
        if (ikind[b, j] == "a") print "  " ikey[b, j] "=" ival[b, j] ","
        else if (ikind[b, j] == "c") print "  " ival[b, j]
    }
    print " /"
}
function wt_type(b,    v) { v = lc(getkey(b, "type")); gsub(/['" ]/, "", v); return v }

{ L[++n] = $0 }

END {
    if (n == 0) exit 1
    # ---- parse: title, then namelists / redirections / blanks until the group input
    gstart = n + 1; inb = 0
    for (i = 2; i <= n; ++i) {
        s = trim(L[i]); tail_after_end = ""
        if (inb) {
            if (parse_body(L[i], nb)) { inb = 0; bend[nb] = i }
            continue
        }
        if (substr(s, 1, 1) == "&") {
            hdr = s; sub(/[ \t,\/].*$/, "", hdr)
            ++nb; bname[nb] = lc(substr(hdr, 2)); bstart[nb] = i; bend[nb] = i; inb = 1
            if (parse_body(substr(s, length(hdr) + 1), nb)) inb = 0
            continue
        }
        if (s == "") { kind[i] = "blank"; continue }
        if (toupper(s) ~ /^(DISANG|LISTIN|LISTOUT|DUMPAVE) *=/) { kind[i] = "redir"; continue }
        gstart = i; break
    }
    if (inb) { print "mdin_edit.awk: unterminated &" bname[nb] " namelist" > "/dev/stderr"; exit 2 }
    for (b = 1; b <= nb; ++b) for (j = bstart[b]; j <= bend[b]; ++j) blk[j] = b

    # ---- get
    if (get != "") {
        split(get, g, ":"); b = block_of(lc(g[1])); if (b) print getkey(b, lc(g[2])); exit 0
    }
    # ---- disang on / off
    if (disang != "") {
        for (i = 2; i < gstart; ++i) if (kind[i] == "redir") kind[i] = "drop"
        nwt = 0
        for (b = 1; b <= nb; ++b) {
            if (bname[b] == "dummy") bgone[b] = 1
            if (bname[b] == "wt" && wt_type(b) == "end") bgone[b] = 1
            if (bname[b] == "wt" && wt_type(b) != "end" && !bgone[b]) ++nwt
        }
        c = block_of("cntrl")
        if (disang != "none") { if (c) setkey(c, "nmropt", "1"); add_disang = 1 }
        else if (nwt) add_wtend = 1
        else if (c) unsetkey(c, "nmropt")
    }
    # ---- set / unset
    nset = split(set, S, ";")
    for (s1 = 1; s1 <= nset; ++s1) {
        if (index(S[s1], ":") == 0) continue
        nm = lc(trim(substr(S[s1], 1, index(S[s1], ":") - 1))); body = substr(S[s1], index(S[s1], ":") + 1)
        b = block_of(nm)
        if (!b) { ++nb; bname[nb] = nm; bnew[nb] = 1; bmod[nb] = 1; b = nb }
        # split body on unquoted commas, keeping array continuations with their key
        nkv = 0; cur = ""; q = ""
        for (i = 1; i <= length(body) + 1; ++i) {
            ch = (i <= length(body)) ? substr(body, i, 1) : ","
            if (q != "") { cur = cur ch; if (ch == q) q = ""; continue }
            if (ch == "'" || ch == "\"") { q = ch; cur = cur ch; continue }
            if (ch == ",") {
                cur = trim(cur)
                if (cur != "") { if (index(cur, "=") || nkv == 0) KV[++nkv] = cur; else KV[nkv] = KV[nkv] "," cur }
                cur = ""; continue
            }
            cur = cur ch
        }
        for (k = 1; k <= nkv; ++k) {
            e = index(KV[k], "="); if (!e) continue
            setkey(b, lc(trim(substr(KV[k], 1, e - 1))), trim(substr(KV[k], e + 1)))
        }
    }
    nun = split(unset, U, ";")
    for (u = 1; u <= nun; ++u) {
        if (index(U[u], ":") == 0) continue
        b = block_of(lc(trim(substr(U[u], 1, index(U[u], ":") - 1))))
        if (!b) continue
        nk = split(substr(U[u], index(U[u], ":") + 1), K, ",")
        for (k = 1; k <= nk; ++k) unsetkey(b, lc(trim(K[k])))
    }
    # ---- write
    print L[1]
    c = block_of("cntrl")
    for (i = 2; i < gstart; ++i) {
        if (i in blk) {
            b = blk[i]
            if (i == bstart[b] && !bgone[b]) {
                print_block(b)
                if (b == c) for (b2 = 1; b2 <= nb; ++b2) if (bnew[b2]) print_block(b2)
            }
            continue
        }
        if (kind[i] == "drop") continue
        print L[i]
    }
    if (!c) for (b2 = 1; b2 <= nb; ++b2) if (bnew[b2]) print_block(b2)
    if (add_disang || add_wtend) print "&wt type='END' /"
    if (add_disang) { print "DISANG=" disang; print " &dummy  i=1, "; print " /" }
    if (groups != "0") for (i = gstart; i <= n; ++i) print L[i]
}
