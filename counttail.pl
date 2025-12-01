#!/bin/perl

# AGATCGGAAGAGCA CACGTCTGAACTCCAGTCA

# CTGCCTGCCTGC CTGCA
# CTGCCTGCCTGC CTGCC
# CTGCCTGCCTGC CTGCG

# CTGTA GGCACCATCAAT

use warnings;
use strict;
use POSIX qw/ceil/;

unless(open(SEQ, "$ARGV[0]")){die;}
(my $inputFileName = $ARGV[0]) =~ /^.+$/;
(my $outputFileName = $inputFileName) =~ s/.seq//g;
(my $resultFileName = $outputFileName) =~ s/.+sorted.3.//g;
unless(open(DISCARD1, ">$outputFileName".".discarded.Lvl1.fa")){die;}
unless(open(DISCARD2, ">$outputFileName".".discarded.Lvl2.fa")){die;}
unless(open(RESULT, ">results/$resultFileName".".results.tsv")){die;}

my $kmerLen = 7;

my @countArray;
my @cleanCountArray;
my $readCount = 0;
my $longestSeqLength = 0;
my $longestLvl1CleanSeqLength = 0;
my $longestLvl2CleanSeqLength = 0;
my $discardedSeqCountLvl1 = 0;
my $discardedSeqCountLvl2 = 0;
my $cleanSeqCountLvl1 = 0;
my $cleanSeqCountLvl2 = 0;
while(<SEQ>) {
	chomp $_;
	my $seq = $_;
	my @seqArray = split(//, $seq);
	my $seqLength = @seqArray;

	if ($seqLength > $longestSeqLength) {$longestSeqLength = $seqLength};

	my $cleanFlag = 0;
	#unless ($seq =~ /CTGCCTGC/ or $seq =~ /CTGTAGGC/) {$cleanFlag = 1; $cleanSeqCount++;} else {$cleanFlag = 0; $discardedSeqCount++;}
    if ($seq =~ /CTGCCTGC/ or $seq =~ /CTGTAGGC/) {
        $cleanFlag = 0; $discardedSeqCountLvl1++;
    	print DISCARD1 "$seq\n";        
    } elsif ($seq =~ /CTGC/ or $seq =~ /CTGT/) {
        $cleanFlag = 1; $discardedSeqCountLvl2++; $cleanSeqCountLvl1++;
		print DISCARD2 "$seq\n";
    } else {
        $cleanFlag = 2; $cleanSeqCountLvl2++; $cleanSeqCountLvl1++;
    }

    #print "$cleanFlag\t$seq\n";


	for (my $i = 0; $i < $seqLength ; $i++){

		for (my $j = 0; $j < 24; $j ++){
			$countArray[$i][$j] += 0;
		} 

        my $currentBase = substr($seq, $i, $kmerLen);

		if ($currentBase =~ /^A/) { $countArray[$i][0] += 1; } else { $countArray[$i][0] += 0 ; }
		if ($currentBase =~ /^C/) { $countArray[$i][1] += 1; } else { $countArray[$i][1] += 0 ; }
		if ($currentBase =~ /^G/) { $countArray[$i][2] += 1; } else { $countArray[$i][2] += 0 ; }
		if ($currentBase =~ /^T/) { $countArray[$i][3] += 1; } else { $countArray[$i][3] += 0 ; }
		if ($currentBase =~ /^CTGCA/) {$countArray[$i][4] += 1; } else { $countArray[$i][4] += 0 ; }
		if ($currentBase =~ /^CTGCC/) {$countArray[$i][5] += 1; } else { $countArray[$i][5] += 0 ; }
		if ($currentBase =~ /^CTGCG/) {$countArray[$i][6] += 1; } else { $countArray[$i][6] += 0 ; }
		if ($currentBase =~ /^CTGTA/) {$countArray[$i][7] += 1; } else { $countArray[$i][7] += 0 ; }

		if ($cleanFlag >= 1){
			if ($longestLvl1CleanSeqLength < $seqLength) {$longestLvl1CleanSeqLength = $seqLength} ;
			if ($currentBase =~ /^A/) { $countArray[$i][8] += 1;} else { $countArray[$i][8] += 0 };
			if ($currentBase =~ /^C/) { $countArray[$i][9] += 1;} else { $countArray[$i][9] += 0 };
			if ($currentBase =~ /^G/) { $countArray[$i][10] += 1;} else { $countArray[$i][10] += 0 };
			if ($currentBase =~ /^T/) { $countArray[$i][11] += 1;} else { $countArray[$i][11] += 0 };
			if ($currentBase =~ /^CTGCA/) {$countArray[$i][12] += 1;} else { $countArray[$i][12] += 0 };
			if ($currentBase =~ /^CTGCC/) {$countArray[$i][13] += 1;} else { $countArray[$i][13] += 0 };
			if ($currentBase =~ /^CTGCG/) {$countArray[$i][14] += 1;} else { $countArray[$i][14] += 0 };
			if ($currentBase =~ /^CTGTA/) {$countArray[$i][15] += 1;} else { $countArray[$i][15] += 0 };
		} 

		if ($cleanFlag >= 2){
			if ($longestLvl2CleanSeqLength < $seqLength) {$longestLvl2CleanSeqLength = $seqLength} ;
			if ($currentBase =~ /^A/) { $countArray[$i][16] += 1;} else { $countArray[$i][16] += 0 };
			if ($currentBase =~ /^C/) { $countArray[$i][17] += 1;} else { $countArray[$i][17] += 0 };
			if ($currentBase =~ /^G/) { $countArray[$i][18] += 1;} else { $countArray[$i][18] += 0 };
			if ($currentBase =~ /^T/) { $countArray[$i][19] += 1;} else { $countArray[$i][19] += 0 };
			if ($currentBase =~ /^CTGCA/) {$countArray[$i][20] += 1;} else { $countArray[$i][20] += 0 };
			if ($currentBase =~ /^CTGCC/) {$countArray[$i][21] += 1;} else { $countArray[$i][21] += 0 };
			if ($currentBase =~ /^CTGCG/) {$countArray[$i][22] += 1;} else { $countArray[$i][22] += 0 };
			if ($currentBase =~ /^CTGTA/) {$countArray[$i][23] += 1;} else { $countArray[$i][23] += 0 };
		}

	}

	$readCount ++;
    if ($readCount % 10000 == 0)  {print "Processed $readCount reads. Current read length at: $longestSeqLength bp.\n"};
}

print RESULT "There are totally $readCount reads, with the longest read(s) being $longestSeqLength bases.\n".
    "\tThere are $cleanSeqCountLvl1 Level 1 clean reads, with the longest read having $longestLvl1CleanSeqLength bases.\n".
    "\t\tThere are $discardedSeqCountLvl1 read(s) discarded after filtering for \"CTGCCTGC\" or \"CTGTAGGC\".\n".
    "\tThere are $cleanSeqCountLvl2 Level 2 clean reads, with the longest read having $longestLvl2CleanSeqLength bases.\n".
    "\t\tThere are additional $discardedSeqCountLvl2 read(s) discarded after filtering for \"CTGC\" or \"CTGT\" further.\n";
print RESULT "Postion\tA\tC\tG\tT\tCTGCA\tCTGCC\tCTGCG\tCTGTA\t(A)\t(C)\t(G)\t(T)\t(CTGCA)\t(CTGCC)\t(CTGCG)\t(CTGTA)\t((A))\t((C))\t((G))\t((T))\t((CTGCA))\t((CTGCC))\t((CTGCG))\t((CTGTA))\n";

for (my $i = 0; $i < $longestSeqLength ; $i++){
	my $position = $i + 1;
	print RESULT "$position";
    for (my $j = 0; $j < 24; $j++){    
       print RESULT "\t$countArray[$i][$j]";
    }
    print RESULT "\n";
}

close SEQ;
close DISCARD1;
close DISCARD2;
close RESULT;

exit;
