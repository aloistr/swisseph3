#!/usr/bin/perl
# docs_examples.pl (added 27-nov-2026): runs the swetest examples of the
# documentation and compares their output with the output printed there.
# An example is a line "swetest ..." followed by output lines, either
# indented by 4 blanks (SE3 docs) or inside a ``` block (SE2 docs). Lines
# are matched by their text with the numbers taken out (an output line may
# also be the beginning of a documented line with a remark added); the
# numbers must agree within 1.5 units of the last decimal printed in the
# documentation. Examples without a date (-b, -bj) are skipped.
# usage: ./docs_examples.pl [-v] [-s path_to_swetest] file.md ...
use strict;
use warnings;
use Getopt::Std;
use Cwd qw(abs_path);

my %opt;
getopts('vs:', \%opt);
my $swetest = abs_path($opt{s} // '../swetest');
die "swetest not found\n" if (!defined $swetest || !-x $swetest);
# examples that the text itself says were made otherwise (part of the arguments, reason)
my $skip_list = [
  { args => '-sid44 -sidbit4096', why => 'computed with a special swetest (Newcomb precession), 10f_ayanamshas.md' },
];
my $nerr = 0;
for my $file (@ARGV) {
  my $pp_read = { file => $file };
  my $examples = read_examples($pp_read);
  for my $ex (@$examples) {
    my $skip = (grep { index($ex->{args}, $_->{args}) >= 0 } @$skip_list)[0];
    if (defined $skip) {
      print "SKIP    $ex->{file}:$ex->{line} ($skip->{why})\n" if ($opt{v});
      next;
    }
    my $pp_check = { example => $ex, swetest => $swetest, verbose => $opt{v} };
    my $res = check_example($pp_check);
    $nerr++ if ($res ne 'OK' && $res ne 'SKIP');
  }
}
print "$nerr examples with differences\n";
exit($nerr > 0 ? 1 : 0);

# all examples of a file: [ { file, line, args, expected => [ lines ] } ]
sub read_examples {
  my ($pp) = @_;
  my @ex;
  open(my $fh, '<', $pp->{file}) or die "$pp->{file}: $!";
  my @lines = <$fh>;
  close($fh);
  s/\r?\n$// for @lines;
  my $in_fence = 0;
  for (my $i = 0; $i < @lines; $i++) {
    if ($lines[$i] =~ /^```/) {
      $in_fence = !$in_fence;
      next;
    }
    my $indent = $in_fence ? ' {0,4}' : ' {4}';
    next if ($lines[$i] !~ /^$indent(?:\\?\$ )?swetest\s+(.*?)\s*$/);
    my $e = { file => $pp->{file}, line => $i + 1, args => $1, expected => [] };
    for (my $k = $i + 1; $k < @lines; $k++) {
      last if ($in_fence && $lines[$k] =~ /^```/);
      last if (!$in_fence && $lines[$k] !~ /^ {4}\S/);
      last if ($lines[$k] =~ /^\s*(?:\\?\$ )?swetest\s/);
      my $l = $lines[$k];
      $l =~ s/^\s+|\s+$//g;
      # lines shortened in the documentation are not compared
      push(@{$e->{expected}}, $l) if ($l ne '' && $l !~ /\.\.\./);
    }
    push(@ex, $e) if (@{$e->{expected}} > 0);
  }
  return \@ex;
}

# text of a line with the numbers replaced by '#', blanks removed
sub skeleton {
  my ($line) = @_;
  my $s = $line;
  $s =~ s/-?\d+(?:\.\d+)?/#/g;
  $s =~ s/\s+//g;
  return $s;
}

# numbers of a line, each with its number of decimals
sub numbers {
  my ($line) = @_;
  my @n;
  while ($line =~ /(-?\d+(?:\.(\d+))?)/g) {
    push(@n, { v => $1, dec => defined $2 ? length($2) : 0 });
  }
  return \@n;
}

# runs one example; returns OK, SKIP, DIFF or MISSING
sub check_example {
  my ($pp) = @_;
  my $ex = $pp->{example};
  my $where = "$ex->{file}:$ex->{line}";
  if ($ex->{args} !~ /(?:^|\s)-bj?[-\d]/) {
    print "SKIP    $where (no date): swetest $ex->{args}\n" if ($pp->{verbose});
    return 'SKIP';
  }
  my @out = `cd /tmp && $pp->{swetest} $ex->{args} 2>&1`;
  s/^\s+|\s+$//g for @out;
  my %used;
  my $state = 'OK';
  my $worst = 0;
  for my $e (@{$ex->{expected}}) {
    my $sk = skeleton($e);
    my $found;
    for (my $i = 0; $i < @out; $i++) {
      next if ($used{$i} || skeleton($out[$i]) ne $sk);
      $found = $i;
      last;
    }
    # the documentation may add a remark to an output line, e.g. "(IAE 1989: ...)":
    # then the output line is the beginning of the documented line
    if (!defined $found) {
      for (my $i = 0; $i < @out; $i++) {
        my $so = skeleton($out[$i]);
        next if ($used{$i} || length($so) < 4 || index($sk, $so) != 0);
        $found = $i;
        last;
      }
    }
    if (!defined $found) {
      print "MISSING $where: swetest $ex->{args}\n        expected: $e\n";
      return 'MISSING';
    }
    $used{$found} = 1;
    my $ne = numbers($e);
    my $na = numbers($out[$found]);
    for (my $k = 0; $k < @$ne && $k < @$na; $k++) {
      my $unit = 10 ** -$ne->[$k]{dec};
      my $d = abs($na->[$k]{v} - $ne->[$k]{v}) / $unit;
      $worst = $d if ($d > $worst);
      if ($d > 1.5) {
        $state = 'DIFF';
        print "DIFF    $where: swetest $ex->{args}\n        expected: $e\n        actual:   $out[$found]\n";
        last;
      }
    }
  }
  printf("%-7s %s (largest difference %.1f units of the last decimal)\n", $state, $where, $worst) if ($pp->{verbose} || $state ne 'OK');
  return $state;
}
