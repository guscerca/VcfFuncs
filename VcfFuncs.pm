package VcfFuncs;

use strict;

sub prepare_for_tabix{
  my ($file) = @_;


  my $debug =  0;

  # Check if gzip exists, otherwise creates
  my $bgziped = "$file.gz";
  if( ! -e $bgziped ){
    print STDERR "BGzipping $file...\n";
    `bgzip $file  -c > $bgziped;`;
    print STDERR "DONE!\n";
  }

  if( ! -e "$file.gz.tbi" ){
    my $cmd = "tabix -p vcf $bgziped";
    print "$cmd\n" if $debug;
    print STDERR "Tabix indexing $file...\n";
    `$cmd`;
    print STDERR "DONE!\n";
  }

  check_existence_bgz_index_file( $file );
}

sub prepare_for_tabix_custom{
  my ($file,$seq,$begin,$end) = @_;

  my $debug =  0;

  # Check if gzip exists, otherwise creates
  my $bgziped = "$file.gz";
  if( ! -e $bgziped ){
    print STDERR "BGzipping $file...\n";
    `bgzip $file  -c > $bgziped;`;
    print STDERR "DONE!\n";
  }

  if( ! -e "$file.gz.tbi" ){
    my $cmd = "tabix -s $seq -b $begin -e $end $bgziped";
    print "$cmd\n" if $debug;
    print STDERR "Tabix indexing $file...\n";
    `$cmd`;
    print STDERR "DONE!\n";
  }

  check_existence_bgz_index_file( $file );
}

sub check_existence_bgz_index_file{
  my ($file) = @_;

  my $effective_file;
  if( $file =~ /.gz$/ ){
    $effective_file = $file;
  }else{
    $effective_file = "$file.gz";
  }

  die "\nERROR: Unable to find compressed VCF file: \"$effective_file\"!\n\n" if( ! -e $effective_file );
  die "\nERROR: Unable to find index file of VCF: \"$effective_file.tbi\"!\n\n" if( ! -e "$effective_file.tbi" );

}

sub return_tabix_lines{
  my ($file, $chrom, $coord) = @_;

  my $debug =  0;

  check_existence_bgz_index_file( $file );

  my $effective_file;
  if( $file =~ /.gz$/ ){
    $effective_file = $file;
  }else{
    $effective_file = "$file.gz";
  }

  my $cmd = "tabix $effective_file $chrom:$coord-$coord";

  print "$cmd\n" if $debug;

  my $buffer_tabix = `$cmd`;
  print "Output:>>$buffer_tabix<<<\n" if $debug;
  getc() if $debug;

  my @results;
  foreach my $line ( split "\n", $buffer_tabix ){
    my @cols_tabix = split "\t", $line;
    print "VcfFuncs::return_tabix_lines: " . $line . "\n" if $debug;
    push @results, $line if ( $cols_tabix[1] == $coord );
  }

  getc() if $debug;
  return @results;
}

sub return_tabix_lines_custom{
  my ($file, $chrom, $coord_start, $coord_end ) = @_;

  my $debug =  0;

  check_existence_bgz_index_file( $file );

  my $effective_file;
  if( $file =~ /.gz$/ ){
    $effective_file = $file;
  }else{
    $effective_file = "$file.gz";
  }

  my $cmd;
  
  print "CHROM: $chrom   START: $coord_start END: $coord_end\n" if $debug;
  if( defined($coord_start) && ( not defined( $coord_end) ) ){
  	$cmd = "tabix $effective_file $chrom:$coord_start-$coord_start";
  }elsif( ( not defined($coord_start) ) && ( not defined( $coord_end) ) ){
  	$cmd = "tabix $effective_file $chrom";  	
  }else{
  	$cmd = "tabix $effective_file $chrom:$coord_start-$coord_end";  	
  }

  print "$cmd\n" if $debug;

  my $buffer_tabix = `$cmd`;
  print "Output:>>$buffer_tabix<<<\n" if $debug;
  #getc() if $debug;

  my @results;
  foreach my $line ( split "\n", $buffer_tabix ){
    my @cols_tabix = split "\t", $line;
    print "VcfFuncs::return_tabix_lines: " . $line . "\n" if $debug;
    push @results, $line;
  }

  #getc() if $debug;
  return @results;
}


sub return_snps_tabix_lines{
  my ($file, $chrom, $coord) = @_;

  my $debug = 0;


  my @tabix_lines = return_tabix_lines( $file, $chrom, $coord );

  my @results;

  # Return lines only containing substitutions
  # Disregard lines in which only indel is being report
  # Report an error if the lines mixes indels with substitutions
  foreach my $line ( @tabix_lines ){
    my @cols_tabix = split "\t", $line;

    print "VcfFuncs::return_snps_tabix_lines: " . $line ."\n" if $debug;

    my $indels = 0;
    my $subst  = 0;

    my $alt = $cols_tabix[4];
    my $ref = $cols_tabix[3];

    foreach my $allele ( split ",", $alt ) {
      $subst++ if length($allele) == length( $ref )
      && $allele ne $ref;

      $indels++ if length($allele) != length( $ref );
    }

    # Error if line report indels and substitutions
    if ( $indels !=0 && $subst != 0 ){
      die "Following VCF line reports indels and subsitutions. The current code does not know"
      . "how to deal with those\n" . $line ;

    # Next if the line report only indels
    }elsif( $indels != 0 && $subst == 0 ){
      next;
    }else{
      # Store in the results if line only reports substitutions
      push @results, $line;
    }

  }

  getc() if $debug;
  return @results;
}

sub return_single_tabix_line{
  my ($file, $chrom, $coord, $func) = @_;

  my $debug =  0;

  check_existence_bgz_index_file( $file );

  my @tabix_lines = $func->( $file, $chrom, $coord );

  if( scalar(@tabix_lines) > 1 ){
    print STDERR
    "More than one line reporting substitutions/indels in the same postion:\n";

    foreach my $curr_line ( @tabix_lines ){
      print $curr_line . "\n";
    }
    exit(1);
  }

  return $tabix_lines[0];
}

sub return_genotype {
  my ( $ref, $alt, $geno_value ) = @_;

  $alt = $ref if $alt eq '.';

  my @alleles = split ",", $alt;
  unshift @alleles, $ref;

  if ( $geno_value =~ /\.\|\./ || $geno_value =~ /\.\/\./ ) {

    #print $geno_value . "\n";
    #getc();
    return '?';
  }

  my @allele_codes = split( /[|\/]/, $geno_value );

  my $allele1 = $alleles[ $allele_codes[0] ];
  my $allele2 = $alleles[ $allele_codes[1] ];

  if (   not defined($allele1)
  || not defined($allele2) )
  {
    return -1;
  }
  else {

    if ( $allele1 eq $allele2 ) {
      return $allele1;
    }
    else {
      return $allele1 . "," . $allele2;
    }

  }
  die "Error on VcfFuncs::return_genotype. I should have never get to here!\n";
}

sub report_genotype_parsing_error {
  my ( $vcf, $line, $geno_value, $sample  ) = @_;

  die "Error on line:\n$line\nUnrecognizable genotype \'"
  . $geno_value
  . "\' for sample "
  . $sample
  . " on VCF $vcf.";

}


sub allele_freq{
	my ($line, $num_samples, $ref_hash_allele_freq ) = @_;
	
	my $debug = 0;
	
	my( %site_info, @geno, @geno_info );
	
	parse_vcf_line( $line, $num_samples, \%site_info, \@geno, \@geno_info );
	
	my %count_alleles;
	my $num_non_missing = 0;	
	for ( my $ind = 0 ; $ind < $num_samples; $ind++ ) {
		my $genotype = return_genotype( $site_info{ref}, $site_info{alt}, $geno[$ind] );
		
		# if het
		if ( $genotype =~ "," ) {
			foreach my $curr_allele ( split ",", $genotype ){
				$count_alleles{$curr_allele} +=  1;
				$num_non_missing++;				
			} 
			print "In VcfFuncs::allele_freq: $genotype is het.\n" if $debug;
		}

		# else if missing
		elsif ( $genotype eq "?" ) {
			print "In VcfFuncs::allele_freq: $genotype is missing.\n" if $debug;
			next;
		}
		# else assume as homo
		else {
			print "In VcfFuncs::allele_freq: $genotype is homo.\n" if $debug;
			$count_alleles{$genotype} += 2;
			$num_non_missing += 2;
		}
	}
	
	# Calculate frequency
	my %freq_alleles;
	foreach my $curr_allele (keys %count_alleles){
		$ref_hash_allele_freq->{ $curr_allele } =  $count_alleles{ $curr_allele } / $num_non_missing;
		
		print "Allele $curr_allele    count:" . $count_alleles{ $curr_allele } . 
			" freq:" . $ref_hash_allele_freq->{ $curr_allele } . "\n"
			if ( $debug );		
	}
}

sub major_minor_alleles{
	my ($line, $num_samples ) = @_;
			
	my $debug = 0;
	my %allele_freq;
	
	if ( $debug ){
		print "VcfFuns::major_minor_alleles\n";
		getc();
	}
	
	allele_freq( $line, $num_samples, \%allele_freq );
	
	my $num_alleles = scalar( keys %allele_freq );
	
	die "ERROR: I don't know how to deal with sites with more then 2 alleles. The following sites has " 
		. $num_alleles . " alleles:\n" . $line . "\n\n" if $num_alleles > 2;
	
	
	my @sorted_alleles = sort { $allele_freq{$a} <=> $allele_freq{$b} } keys %allele_freq;
		
	return ( $sorted_alleles[$#sorted_alleles], $sorted_alleles[0] )
}

sub parse_vcf_line{
	my ($line, $num_samples, $ref_hash_site_info, $ref_arr_geno, $ref_arr_geno_info) = @_;
	
	my @cols = split "\t", $line;

	
	$ref_hash_site_info->{chrom} = $cols[0];
	$ref_hash_site_info->{coord} = $cols[1];
	$ref_hash_site_info->{ref}   = $cols[3];
	$ref_hash_site_info->{alt}   = $cols[4];
	$ref_hash_site_info->{info}  = $cols[7];
	
	
	my $cont_sample = 0;
	for ( my $ind = 9 ; $ind <= ( $num_samples + 8 ) ; $ind++ ) {
		my ( $geno_value, $info_value ) = split ":", $cols[$ind];
		
		$ref_arr_geno->[$cont_sample] = $geno_value;
		$ref_arr_geno_info->[$cont_sample] = $info_value;
		
		$cont_sample++;
	}
}


# Reading sample names from VCF file
sub read_sample_names{

  my ($vcf) = @_;

  my $debug = 0;

  open IN, $vcf or die "Unable to open file $vcf\n";

  my @col_map;
  while (<IN>) {
    my $line = $_;

    die "Unable to find #CHROM line on file $vcf!\n" if $line !~ /^#/;
    next if $line !~ /^#CHROM/;

    chomp $line;
    my @cols = split "\t", $line;

    for ( my $ind = 9 ; $ind <= $#cols ; $ind++ ) {
      $col_map[$ind - 9] = $cols[$ind];
      print "Column:$ind Sample:" . $col_map[$ind - 9] . "\n" if $debug;
    }

    last;
  }
  getc() if $debug;
  close(IN);
  return @col_map;
}

sub generate_vcf_header_chrom_section {
	my ($ref) = @_;

	my $content = '';

	my $result = `infoseq -sequence $ref | awk '{print \$3,\$6}' | tail -n +2`;
  my @lines = split "\n", $result;

  foreach my $curr_line ( @lines ){
    my ($chrom,$length) = split " ", $curr_line;
    $content .= "##contig=<ID=$chrom,length=$length>\n";
  }

  $content =~ s/\n$//;
  return $content;
}


return 1;
