set -e;
BT=${BT-../../bin/bedtools}
htsutil=${htsutil-../htsutil}

FAILURES=0;

check()
{
	if diff $1 $2; then
    	echo ok
	else
    	FAILURES=$(expr $FAILURES + 1);
		echo fail
	fi
}

$htsutil samtoindexedbam one_block.sam one_block.bam
$htsutil samtoindexedbam two_blocks.sam two_blocks.bam
$htsutil samtoindexedbam test-multi.sam test-multi.bam
$htsutil samtoindexedbam test-multi.2.sam test-multi.2.bam

##################################################################
#  Test one block matches all BEDs
##################################################################
echo -e "    multicov.t1...\c"
echo \
"chr1	15	20	a1	1	+	1
chr1	15	27	a2	2	+	1
chr1	15	20	a3	3	-	1
chr1	15	27	a4	4	-	1" > exp
$BT multicov -bams one_block.bam -bed multicov.bed > obs
check obs exp
rm obs exp

##################################################################
#  Test one block matches based on _same_ strand
##################################################################
echo -e "    multicov.t2...\c"
echo \
"chr1	15	20	a1	1	+	0
chr1	15	27	a2	2	+	0
chr1	15	20	a3	3	-	1
chr1	15	27	a4	4	-	1" > exp
$BT multicov -bams one_block.bam -bed multicov.bed -s > obs
check obs exp
rm obs exp

##################################################################
#  Test one block matches based on _different_ strands
##################################################################
echo -e "    multicov.t3...\c"
echo \
"chr1	15	20	a1	1	+	1
chr1	15	27	a2	2	+	1
chr1	15	20	a3	3	-	0
chr1	15	27	a4	4	-	0" > exp
$BT multicov -bams one_block.bam -bed multicov.bed -S > obs
check obs exp
rm obs exp

##################################################################
#  Test split alignment matches 
##################################################################
echo -e "    multicov.t4...\c"
echo \
"chr1	15	20	a1	1	+	1
chr1	15	27	a2	2	+	1
chr1	15	20	a3	3	-	1
chr1	15	27	a4	4	-	1" > exp
$BT multicov -bams two_blocks.bam -bed multicov.bed > obs
check obs exp
rm obs exp

##################################################################
#  Test split alignment matches with -split
##################################################################
echo -e "    multicov.t5...\c"
echo \
"chr1	15	20	a1	1	+	0
chr1	15	27	a2	2	+	1
chr1	15	20	a3	3	-	0
chr1	15	27	a4	4	-	1" > exp
$BT multicov -bams two_blocks.bam -bed multicov.bed -split > obs
check obs exp
rm obs exp

##################################################################
#  Test split alignment matches with -split and -s
##################################################################
echo -e "    multicov.t6...\c"
echo \
"chr1	15	20	a1	1	+	0
chr1	15	27	a2	2	+	0
chr1	15	20	a3	3	-	0
chr1	15	27	a4	4	-	1" > exp
$BT multicov -bams two_blocks.bam -bed multicov.bed -split -s > obs
check obs exp
rm obs exp

##################################################################
#  Test split alignment matches with -split and -S
##################################################################
echo -e "    multicov.t7...\c"
echo \
"chr1	15	20	a1	1	+	0
chr1	15	27	a2	2	+	1
chr1	15	20	a3	3	-	0
chr1	15	27	a4	4	-	0" > exp
$BT multicov -bams two_blocks.bam -bed multicov.bed -split -S > obs
check obs exp
rm obs exp

##################################################################
#  Test split alignment matches with -split and -f
##################################################################
echo -e "    multicov.t8...\c"
echo \
"chr1	15	20	a1	1	+	0
chr1	15	27	a2	2	+	1
chr1	15	20	a3	3	-	0
chr1	15	27	a4	4	-	1" > exp
$BT multicov -bams two_blocks.bam -bed multicov.bed -split -f 0.01 > obs
check obs exp
rm obs exp

##################################################################
# Two of twelve BED bases overlap an alignment block, so -f 0.10 passes.
##################################################################
echo -e "    multicov.t9...\c"
echo \
"chr1	15	20	a1	1	+	0
chr1	15	27	a2	2	+	1
chr1	15	20	a3	3	-	0
chr1	15	27	a4	4	-	1" > exp
$BT multicov -bams two_blocks.bam -bed multicov.bed -split -f 0.10 > obs
check obs exp
rm obs exp


##################################################################
#  Test when one of the iterator returns an empty set
##################################################################
echo -e "    multicov.t10...\c"
echo \
"chr1	0	250	4	0
chr1	500	1000	0	4"	>	exp
$BT multicov -bams test-multi.bam test-multi.2.bam -bed test-multi.bed > obs
check obs exp
rm obs exp




##################################################################
# With contiguous BAM alignments, -split and ordinary -f agree.
# Short, exact-threshold, and just-below-threshold query intervals.
##################################################################
printf 'chr1\t0\t10\nchr1\t0\t15\nchr1\t0\t60\nchr1\t0\t61\n' > fraction.bed
echo -e "    multicov.t11...\c"
printf 'chr1\t0\t10\t1\nchr1\t0\t15\t1\nchr1\t0\t60\t1\nchr1\t0\t61\t0\n' > exp
$BT multicov -bams one_block.bam -bed fraction.bed -split -f 0.5 > obs
check obs exp
echo -e "    multicov.t12...\c"
$BT multicov -bams one_block.bam -bed fraction.bed -f 0.5 > obs
check obs exp

##################################################################
# Reciprocal fractions must be >= the threshold on both sides.
##################################################################
echo -e "    multicov.t13...\c"
printf 'chr1\t0\t10\t0\nchr1\t0\t15\t1\nchr1\t0\t60\t1\nchr1\t0\t61\t0\n' > exp
$BT multicov -bams one_block.bam -bed fraction.bed -split -f 0.5 -r > obs
check obs exp
echo -e "    multicov.t14...\c"
$BT multicov -bams one_block.bam -bed fraction.bed -f 0.5 -r > obs
check obs exp

##################################################################
# Exact full overlap passes in both directions.
##################################################################
echo -e "    multicov.t15...\c"
printf 'chr1\t0\t30\n' > fraction.bed
printf 'chr1\t0\t30\t1\n' > exp
$BT multicov -bams one_block.bam -bed fraction.bed -split -f 1 -r > obs
check obs exp

##################################################################
# BED12 query footprint excludes its intron, even when BAM is split.
# BAM's second block starts at 25. Both five-base query blocks
# are fully covered. The 20-base outer span is not the denominator.
##################################################################
echo -e "    multicov.t16...\c"
printf 'chr1\t10\t30\tquery\t0\t-\t10\t30\t0\t2\t5,5\t0,15\n' > fraction.bed
printf 'chr1\t10\t30\tquery\t0\t-\t10\t30\t0\t2\t5,5\t0,15\t1\n' > exp
$BT multicov -bams two_blocks.bam -bed fraction.bed -split -f 1 > obs
check obs exp
rm fraction.bed obs exp

rm *.bam *.bai
[[ $FAILURES -eq 0 ]] || exit 1;
