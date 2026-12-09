set -eo pipefail
BT=${BT-../../bin/bedtools}

# Only the nonempty gap between disjoint mates can have an inner-span hit.
inner=$("$BT" pairtobed -a pairs.bedpe -b intervals.bed -type ispan | cut -f7,14)
diff -u <(printf 'separated\tgap\nreversed\tgap\n') <(printf '%s\n' "$inner")

no_inner=$("$BT" pairtobed -a pairs.bedpe -b intervals.bed -type notispan | cut -f7)
diff -u <(printf 'overlapping\ntouching\nnested\n') <(printf '%s\n' "$no_inner")
