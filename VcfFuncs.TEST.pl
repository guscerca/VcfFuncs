#!/usr/bin/env perl
##!/bin/env perl

use strict;

use FindBin;
use lib "$FindBin::Bin";

use VcfFuncs;

my $file =  $ARGV[0];
my $chrom =  $ARGV[1];
my $coord =  $ARGV[2];


my $usage = "$0 <vcf file> <chrom> <coord>";
die $usage . "\n" if( scalar(@ARGV) != 3 );

VcfFuncs::prepare_for_tabix( $file );

my @lines = VcfFuncs::return_tabix_lines( $file, $chrom, $coord );

foreach my $curr_line ( @lines ){
  print $curr_line . "\n";
}


my $single_line = VcfFuncs::return_tabix_single_line( $file, $chrom, $coord, VcfFuncs::return_tabix_lines );

print $single_line . "\n";
