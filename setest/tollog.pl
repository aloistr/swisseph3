#!/usr/bin/perl
# Summarizes the log of SETEST_TOLLOG (checkpoints.c): per test case and
# quantity (name without index) the number of comparisons, the largest
# deviation and the tolerance; lists those whose largest deviation is
# greater than 0 and smaller than the tolerance / factor (default 30), i.e.
# tolerances that could be tightened. Recorded values (CHECK_D) compared
# with an unchanged t.exp have deviation 0 and are not listed.
# usage: SETEST_TOLLOG=/tmp/tol.log ./setest t; ./tollog.pl [-f factor] /tmp/tol.log
use strict;
use warnings;
my $factor = 30;
if (@ARGV && $ARGV[0] eq "-f") {
  shift @ARGV;
  $factor = shift @ARGV;
}
my (%n, %max, %tol);
while (my $line = <>) {
  my ($case, $name, $diff, $tol) = split(" ", $line);
  next if (!defined $tol);
  $name =~ s/\[\d+\]$//;
  my $k = "$case $name";
  $n{$k}++;
  $max{$k} = $diff if (!defined $max{$k} || $diff > $max{$k});
  $tol{$k} = $tol if (!defined $tol{$k} || $tol > $tol{$k});
}
for my $k (sort { my ($a1, $a2) = split /[. ]/, $a; my ($b1, $b2) = split /[. ]/, $b; $a1 <=> $b1 || $a2 <=> $b2 || $a cmp $b } keys %n) {
  next if ($max{$k} == 0 || $max{$k} * $factor >= $tol{$k});
  my ($c, $v) = split / /, $k;
  printf "%-7s %-26s n %5d max %.2e tol %.2e ratio %.0f\n", $c, $v, $n{$k}, $max{$k}, $tol{$k}, $tol{$k} / $max{$k};
}
