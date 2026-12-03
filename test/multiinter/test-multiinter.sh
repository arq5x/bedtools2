set -e

BT=${BT-../../bin/bedtools}
case "$BT" in
    /*) ;;
    *) BT="$PWD/$BT" ;;
esac
work=$(mktemp -d "${TMPDIR:-.}/multiinter.XXXXXX")
work=$(cd "$work" && pwd)
trap 'rm -rf "$work"' EXIT
cd "$work"

printf 'chr1\t1\t4\n' > a.bed
printf 'chr1\t3\t5\n' > b.bed
printf 'chr1\t10\n' > genome.txt

"$BT" multiinter -i a.bed b.bed > without-header.bed
"$BT" multiinter -header -i a.bed b.bed > table.tsv
"$BT" multiinter -bed-header -i a.bed b.bed > with-header.bed
printf '#chrom\tstart\tend\tnum\tlist\ta.bed\tb.bed\n' > expected
head -1 with-header.bed > observed
diff -u expected observed
sed '1s/^#//' with-header.bed > observed
diff -u table.tsv observed
sed '1d' with-header.bed > observed
diff -u without-header.bed observed

"$BT" genomecov -i with-header.bed -g genome.txt -bga > observed
"$BT" genomecov -i without-header.bed -g genome.txt -bga > expected
diff -u expected observed
echo 'BED header, table header, headerless output and genome coverage passed'
