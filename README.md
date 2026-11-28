#### TL;DR: Reads DNA sequences from a FASTA file, finds the longest _k-mer_(s) present in at least a given percentage of them, and reports where each of these _k-mers_ occurs in every sequence.

# Assignment 1: Longest common _k-mer_

Program written in python which purpose is compare a set of DNA sequences and find the longest stretch of sequence they share. 

In other words, it will find the longest _k-mer_ ((What is a _k-mer_?)[https://bioinfologics.github.io/post/2018/09/17/_k-mer_-counting-part-i-introduction/]) present in every sequence, or, optionally, in at least a given percentage of the sequences (a _quorum_).

## Usage:
### Input:
A FASTA file (including multi-line files) containing two or more DNA sequences with only valid nucleotide bases ["A", "C", "G", "T"], in upper case, lower case, or a mix of both, provided as the first command-line argument.
Optionally, a quorum: a number between 1 and 100 (inclusive), provided as the second command-line argument (decimal values are also valid, and will be rounded down to the nearest integer). It represents the minimum percentage of sequences in which a _k-mer_ must be present. If it is not provided, the quorum is 100 (i.e. the _k-mer_ must be present in all sequences).

### Output:
#### A table, tab separated, written to STDOUT:
The first row is the header line, as shown in the example below, with the following columns (in this order):k-mer, Length, Sequences; The name of each sequence, in the same order as in the input file.
Each following row represents one longest _k-mer_:
- The _k-mer_, in upper case
- Its length
- Number of sequences in which it is present / total number of sequences (e.g. 2/3)
- For each sequence, the starting position(s) of the _k-mer_ in that sequence, counting from 1, in ascending order, and separated by commas (no spaces). If the _k-mer_ is absent from a sequence, writes - instead.
- If there are tied _k-mers_, writes one row per _k-mer_, sorted alphabetically.


## Examples:
### Input file (example.fasta):
```
>seq_01 Podarcis bocagei
ATGGATTACAGGCCTTAGCA
TTGACCGATTACAT
>seq_02 Podarcis carbonelli
ccgattacagtttgaccgta
>seq_03
TTGACCGAAGATTACATTTGACC
```

### Commands and output:
```
$ python3 FirstName_LastName_StudentNumber-FirstName_LastName_StudentNumber-lcmer.py example.fasta
k-mer   Length  Sequences   seq_01  seq_02  seq_03
GATTACA 7   3/3 4,27    3   10
TTGACCG 7   3/3 21  12  1

$ python3 FirstName_LastName_StudentNumber-FirstName_LastName_StudentNumber-lcmer.py example.fasta 60
k-mer   Length  Sequences   seq_01  seq_02  seq_03
CCGATTACA   9   2/3 25  1   -
```
