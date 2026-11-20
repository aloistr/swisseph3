#!/usr/bin/perl
use strict;
use warnings;
use File::Basename;

sub symbase_from_path {
  my ($path) = @_;
  my $b = basename($path);
  $b =~ s/[^A-Za-z0-9_]/_/g;
  $b = "_$b" if $b =~ /^[0-9]/;
  return "_binary_${b}";
}

sub slurp_bin {
  my ($path) = @_;
  open my $fh, '<:raw', $path or die "cannot open $path: $!\n";
  local $/;
  my $data = <$fh>;
  close $fh;
  return $data;
}

sub emit_c_bytes {
  my ($out, $data) = @_;
  my @b = unpack('C*', $data);
  my $n = @b;
  if ($n == 0) {
    print $out "  0\n";
    return;
  }
  for (my $i = 0; $i < $n; $i += 12) {
    my $end = $i + 11;
    $end = $n - 1 if $end >= $n;
    print $out "  ";
    for (my $j = $i; $j <= $end; $j++) {
      printf $out "0x%02x", $b[$j];
      print $out "," if $j != $n - 1;
      print $out " " if $j != $end;
    }
    print $out "\n";
  }
}

sub main {
  die "usage: $0 input.bin output.c\n" unless @ARGV == 2;
  my ($infile, $outfile) = @ARGV;
  my $sym = symbase_from_path($infile);
  my $data = slurp_bin($infile);
  open my $out, '>:raw', $outfile or die "cannot write $outfile: $!\n";
  print $out "/* generated from $infile - do not edit */\n";
  print $out "#include <stddef.h>\n\n";
  print $out "const unsigned char ${sym}_start\[\] = {\n";
  emit_c_bytes($out, $data);
  print $out "};\n\n";
  print $out "const unsigned char *${sym}_end = ${sym}_start + sizeof(${sym}_start);\n";
  close $out or die "cannot close $outfile: $!\n";
}

main();
