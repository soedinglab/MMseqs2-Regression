#!/bin/sh -e
# clust --set-mode 1 clusters sets of entries (e.g. multimer chains) instead of single entries.
# Each entry is mapped to its set through the third column of the .lookup file and
# entry-level alignments are lifted to set-level edges.
# The first 200 entries of clu.fasta (a few SCOP families with many homologs) are paired
# into 100 "dimers" (set id = entry key / 2).

QUERY="${RESULTS}/query.fasta"
awk '/^>/ { n++ } n > 200 { exit } { print }' "${DATADIR}/clu.fasta" > "${QUERY}"
"${MMSEQS}" createdb "${QUERY}" "${RESULTS}/db" --shuffle 0
awk -F'\t' 'BEGIN { OFS = "\t" } { $3 = int($1 / 2); print }' "${RESULTS}/db.lookup" > "${RESULTS}/db.lookup.tmp"
mv -f "${RESULTS}/db.lookup.tmp" "${RESULTS}/db.lookup"

"${MMSEQS}" search "${RESULTS}/db" "${RESULTS}/db" "${RESULTS}/aln" "${RESULTS}/tmp"
"${MMSEQS}" clust "${RESULTS}/db" "${RESULTS}/aln" "${RESULTS}/clu" --set-mode 1 --threads 1

# keys and members of the set-level clustering are set ids, not entry keys, so createtsv
# would print the wrong names; dump the raw entries instead
"${MMSEQS}" prefixid "${RESULTS}/aln" "${RESULTS}/aln.tsv" --tsv --threads 1
"${MMSEQS}" prefixid "${RESULTS}/clu" "${RESULTS}/clu.tsv" --tsv --threads 1

# clusters: number of set clusters
# covered:  distinct sets assigned to a cluster, out of all sets in the lookup
# assigned: total member entries (equals the set count if every set is in exactly one cluster)
# invalid:  members that are not a known set, have no alignment edge to their representative,
#           or representatives that are not a member of their own cluster
ACTUAL="$(awk -F'\t' '
    FNR == 1 { f++ }
    f == 1 { set[$1] = $3; if (!($3 in known)) { known[$3] = 1; nsets++ } next }
    f == 2 { a = set[$1]; b = set[$2]; edge[a SUBSEP b] = 1; edge[b SUBSEP a] = 1; next }
    {
        if (!($1 in rep)) { rep[$1] = 1; clusters++ }
        assigned++
        if (!($2 in member)) { member[$2] = 1; covered++ }
        if (!($2 in known) || ($1 != $2 && !(($1 SUBSEP $2) in edge))) invalid++
        if ($1 == $2) self[$1] = 1
    }
    END {
        for (r in rep) if (!(r in self)) invalid++
        printf "clusters=%d covered=%d/%d assigned=%d invalid=%d\n", clusters, covered, nsets, assigned, invalid
    }' "${RESULTS}/db.lookup" "${RESULTS}/aln.tsv" "${RESULTS}/clu.tsv")"
TARGET="clusters=25 covered=100/100 assigned=100 invalid=0"
awk -v actual="$ACTUAL" -v target="$TARGET" \
    'BEGIN { print (actual == target) ? "GOOD" : "BAD"; print "Expected: ", target; print "Actual: ", actual; }' \
    > "${RESULTS}.report"
