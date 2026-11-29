#!/usr/bin/perl
# docs_defines.pl (added 27-nov-2026): the #define SE... constants quoted in
# the documentation vs swephexp.h (values evaluated where numeric)
# usage: ./docs_defines.pl ../swephexp.h file.md ...
use strict;
use warnings;

my $hfile = shift @ARGV;
my %h;
open(my $fh, '<', $hfile) or die "$hfile: $!";
while (my $l = <$fh>) {
  $h{$1} = $2 if ($l =~ /^\s*#\s*define\s+(SE\w+)\s+(.+?)\s*(?:\/\*.*|\/\/.*)?$/);
}
close($fh);
my ($ndocs, $nbad) = (0, 0);
for my $f (@ARGV) {
  open(my $fd, '<', $f) or die "$f: $!";
  my $n = 0;
  while (my $l = <$fd>) {
    $n++;
    # one define per line; the value is the rest of the line without a comment
    if ($l =~ /#define\s+(SE\w+)\s+(.*?)\s*(?:\/\*.*|\/\/.*)?$/) {
      my ($k, $v) = ($1, $2);
      $v =~ s/\\//g;
      $ndocs++;
      if (!exists $h{$k}) {
        print "$f:$n: $k not in $hfile (docs: $v)\n";
        $nbad++;
        next;
      }
      my $dv = value($v, \%h);
      my $hv = value($h{$k}, \%h);
      if (defined $dv && defined $hv) {
        if ($dv != $hv) {
          print "$f:$n: $k docs $v = $dv, $hfile $h{$k} = $hv\n";
          $nbad++;
        }
      } elsif (norm($v) ne norm($h{$k})) {
        print "$f:$n: $k docs '$v', $hfile '$h{$k}' (not numeric)\n";
        $nbad++;
      }
    }
  }
  close($fd);
}
print "$ndocs defines in the docs, $nbad differ\n";
exit($nbad > 0 ? 1 : 0);

# numeric value of a define (other SE constants resolved), or undef
sub value {
  my ($expr, $hp) = @_;
  my $e = $expr;
  for (my $i = 0; $i < 5 && $e =~ /\b(SE\w+)\b/; $i++) {
    $e =~ s/\b(SE\w+)\b/exists $hp->{$1} ? "($hp->{$1})" : $1/ge;
  }
  $e =~ s/(\d)[Ll]\b/$1/g;
  $e =~ s/\(int32\)|\(int\)|\(double\)//g;
  return undef if ($e !~ /^[\d\s\.\+\-\*\/\(\)<>|x]+$/);
  my $v = eval $e;
  return $@ ? undef : $v;
}

sub norm {
  my ($s) = @_;
  $s =~ s/\s+//g;
  return $s;
}
