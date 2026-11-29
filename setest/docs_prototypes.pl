#!/usr/bin/perl
# docs_prototypes.pl (added 27-nov-2026): the function prototypes quoted in
# the documentation ("int32 swe_calc(double tjd, ...);") vs swephexp.h:
# number and types of the parameters (names are not compared).
# usage: ./docs_prototypes.pl ../swephexp.h file.md ...
use strict;
use warnings;

my $hfile = shift @ARGV;
my $hdr = read_prototypes({ file => $hfile, header => 1 });
my ($ndocs, $nbad) = (0, 0);
for my $f (@ARGV) {
  my $docs = read_prototypes({ file => $f, header => 0 });
  for my $p (@$docs) {
    $ndocs++;
    my $h = $hdr->{byname}{$p->{name}};
    if (!defined $h) {
      print "$f:$p->{line}: $p->{name}() not in $hfile\n";
      $nbad++;
      next;
    }
    my $dt = join(', ', @{$p->{types}});
    my $ht = join(', ', @{$h->{types}});
    if ($dt ne $ht) {
      print "$f:$p->{line}: $p->{name}()\n    docs:   ($dt)\n    header: ($ht)\n";
      $nbad++;
    }
  }
}
print "$ndocs prototypes in the docs, $nbad differ\n";
exit($nbad > 0 ? 1 : 0);

# prototypes of a file: list of { name, line, types => [ normalized types ] }
# and, for the header, a hash byname
sub read_prototypes {
  my ($pp) = @_;
  open(my $fh, '<', $pp->{file}) or die "$pp->{file}: $!";
  my @lines = <$fh>;
  close($fh);
  my $text = join('', @lines);
  my (@list, %byname);
  # header: ext_def( int32 ) swe_calc(...);  docs: int32 swe_calc(...);
  while ($text =~ /(?:ext_def\s*\(\s*[\w\s\*]+\)|\b(?:int32|int|double|void|char\s*\*|const\s+char\s*\*|AS_BOOL|int64))\s+(swe_\w+)\s*\(([^\)]*)\)\s*;/g) {
    my ($name, $args) = ($1, $2);
    my $line = 1 + (() = substr($text, 0, $-[0]) =~ /\n/g);
    my $p = { name => $name, line => $line, types => param_types($args) };
    push(@list, $p);
    $byname{$name} = $p if ($pp->{header} && !exists $byname{$name});
  }
  return $pp->{header} ? { byname => \%byname } : \@list;
}

# normalized parameter types: names dropped, "[]" as "*", blanks collapsed
sub param_types {
  my ($args) = @_;
  $args =~ s/\\//g;
  $args =~ s/\/\*.*?\*\///gs;
  $args =~ s/\/\/[^\n]*//g;
  $args =~ s/\s+/ /g;
  my @t;
  for my $a (split(/,/, $args)) {
    $a =~ s/^\s+|\s+$//g;
    next if ($a eq '' || $a eq 'void');
    $a =~ s/\[\s*\d*\s*\]/*/g;
    # drop the parameter name (last identifier), keep the type
    $a =~ s/\s*\b(\w+)\s*$// if ($a =~ /\w\s*\**\s*\w+\s*$/ && $a !~ /^(?:int32|int|double|char|AS_BOOL)$/);
    $a =~ s/\s*\*\s*/*/g;
    $a =~ s/^const //;
    $a =~ s/^int\b/int32/;
    # AS_BOOL is an int (sweodef.h)
    $a =~ s/^AS_BOOL$/int32/;
    push(@t, $a);
  }
  return \@t;
}
