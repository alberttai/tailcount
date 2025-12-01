#!/bin/perl
use strict;
use warnings;
use Data::Dumper qw(Dumper);

unless(open(SEQ, "$ARGV[0]")){ die;}
my $kmer_Length = 0;
$kmer_Length = $ARGV[1];
if ($kmer_Length == 0) {$kmer_Length = 3;}

my %positional_kmer;
my %total_kmer;
my $longest_length = 0;
#my @test;
while (<SEQ>){
	my $seq = $_;
	chomp $seq;

#	my %kmer;	
	if (length($seq) >= $kmer_Length){
		if (length($seq) > $longest_length){$longest_length = length($seq);}
		#print "$seq\n";
		for (my $i = 0; $i < length($seq) - $kmer_Length; $i++){
		#for (my $i = 0; $i < 1; $i++){
			my $sub_Seq = substr($seq, $i, $kmer_Length);
			#print "$i, $sub_Seq\n";
			$positional_kmer{$i}{$sub_Seq} += 1;
			$total_kmer{$sub_Seq} += 1;
		} 		

	} else {

	}
	
}



#print Dumper \%total_kmer;
#print Dumper \%positional_kmer;

my @all_kmer = sort keys %total_kmer;
@all_kmer = sort {$a cmp $b} @all_kmer;
my $expected_Kmer_count = 4**$kmer_Length;
my $total_Kmer_count = @all_kmer;
#print "$total_Kmer_count out of $expected_Kmer_count expected. with longest seq length = $longest_length.\n";

for (my $k = 0; $k < @all_kmer; $k++){
	print "$all_kmer[$k]\t";
	for (my $pos = 0; $pos < $longest_length - $kmer_Length ; $pos++){
		if ($positional_kmer{$pos}{$all_kmer[$k]} ne ""){
			print "$positional_kmer{$pos}{$all_kmer[$k]}\t";
		} else {
			print "0\t";
		}
	}
	print "\n";
}

close SEQ;
exit;
