# Lists the alignments of a paired-end BAM whose mate alignment is not in the BAM.
#
# Usage: awk -f PairedBamMates.awk, reading from stdin.
# Input, tab separated and sorted by the first column (sort -k1,1 with LC_ALL=C):
#     QNAME FLAG RNAME POS RNEXT PNEXT TLEN ID
# that is columns 1-4 and 7-9 of SAM, and an id of the alignment (its number in the BAM).
# Output: the id of every alignment to remove, one per line.
#
# Used by the rule FilterPeakBam of workflows/peakfilter.smk: FILTER and BLACKLIST remove
# single alignments, the filtered BAM of paired-end reads has to hold whole pairs.
#
# The decision is made for a pair of alignments, not for a read name. A multi-mapped pair
# has one pair of alignments for each locus, all of them primary alignments with STAR
# --outSAMprimaryFlag AllBestScore, secondary alignments otherwise.
#  1. The alignments of a read name are grouped by locus: the position of the first read
#     and the position of the second read, taken from RNAME and POS of an alignment and
#     from its RNEXT and PNEXT. Mates are the alignments of the two reads at one locus, so
#     of each read as many alignments stay as the other read has there.
#  2. If one read has more alignments at a locus than the other, the ones that stay are
#     chosen in three rounds: partners with the same template length (TLEN without its
#     sign) and the same secondary and supplementary flags, then with the same template
#     length, then any. A mapper writes the alignment of a read once for every alignment
#     of its mate that starts at the same position, the template length tells them apart.
#  3. A secondary or supplementary alignment to which no alignment of the other read
#     points back carries the mate position of the primary alignment (bwa). It stays if an
#     alignment of the other read that stays starts at that position.
# All other alignments are listed: the mate was removed or never was in the BAM, or the
# read is not flagged as one of the two reads of a pair.

BEGIN { FS = "\t"; n = 0 }

function bit(flag, value) { return int(flag / value) % 2 }

# what partners have in common: locus, template length and flags in round 1, locus and
# template length in round 2, the locus in round 3
function bucket(i, round) {
    if (round == 1) return loc[i] SUBSEP tl[i] SUBSEP extra[i]
    if (round == 2) return loc[i] SUBSEP tl[i]
    return loc[i]
}

# alignments without a partner so far: of each bucket the first ones of both reads stay,
# as many as the read with fewer alignments has
function pairup(round,    i, k) {
    split("", free); split("", quota)
    for (i = 1; i <= n; i++)
        if (rn[i] && !stay[i]) free[bucket(i, round), rn[i]]++
    for (i = 1; i <= n; i++) {
        if (!rn[i] || stay[i]) continue
        k = bucket(i, round)
        if (!((k, 0) in quota)) {
            quota[k, 0] = 1
            quota[k, 1] = quota[k, 2] = (free[k, 1] + 0 < free[k, 2] + 0) ? free[k, 1] + 0 : free[k, 2] + 0
        }
        if (quota[k, rn[i]] > 0) {
            quota[k, rn[i]]--
            stay[i] = 1
            starts[rn[i], own[i]] = 1
        }
    }
}

# the alignments 1..n of one read name
function decide(    i, other) {
    split("", cnt); split("", starts)
    for (i = 1; i <= n; i++) {
        stay[i] = 0
        if (rn[i]) cnt[loc[i], rn[i]]++
    }
    pairup(1); pairup(2); pairup(3)
    for (i = 1; i <= n; i++) {
        if (stay[i]) continue
        other = 3 - rn[i]
        if (rn[i] && extra[i] && !((loc[i], other) in cnt) && ((other, mate[i]) in starts)) continue
        print id[i]
    }
    n = 0
}

{
    # compared as strings, read names can look like numbers
    if (n && ($1 "") != (name "")) decide()
    name = $1
    n++
    id[n] = $8
    # 1 first read, 2 second read, 0 no read of a pair
    rn[n] = 0
    if (bit($2, 1) && bit($2, 64) != bit($2, 128)) rn[n] = bit($2, 64) ? 1 : 2
    # 1 secondary, 2 supplementary, 3 both
    extra[n] = bit($2, 256) + 2 * bit($2, 2048)
    own[n] = $3 SUBSEP $4
    mate[n] = ($5 == "=" ? $3 : $5) SUBSEP $6
    loc[n] = (rn[n] == 2) ? mate[n] SUBSEP own[n] : own[n] SUBSEP mate[n]
    tl[n] = ($7 < 0) ? 0 - $7 : $7 + 0
}

END { if (n) decide() }
