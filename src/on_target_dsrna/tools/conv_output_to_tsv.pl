#!/usr/bin/perl

while(<>) {
    chomp;
    s/ sequence/_sequence/g; 
    s/Acc /Acc/g; 
    s/Asy /Asy/g; 
    s/^ *//; 
    s/ +/\t/g;
    @v=split(/\t/);
    print join("\t", @v), "\n";
}
