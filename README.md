#### TL;DR: Reads DNA sequences from a FASTA file, finds the longest _k-mer(s)_ present in at least a given percentage of them, and reports where each of these _k-mers_ occurs in every sequence.

# Assignment 1: Longest common _k-mer_

A Python program whose purpose is to compare a set of DNA sequences and find the longest stretch of 
sequence they share.

In other words, it will find the longest _k-mer_ ([What is a _k-mer_?](https://bioinfologics.github.io/post/2018/09/17/_k-mer_-counting-part-i-introduction/)) present in 
every sequence, or, optionally, in at least a given percentage of the sequences (a _quorum_).
Passing the `both` flag makes a k-mer count as present in a sequence if either it or its reverse 
complement occurs in that sequence.

## Usage:
### Input:
A FASTA file containing two or more DNA sequences (including multiline sequences) with only valid 
nucleotide bases ["A", "C", "G", "T"], in upper case, lower case, or a mix of both, provided as the 
first command-line argument. The file's headers may be space or tab separated. Optionally, a quorum: 
an integer between 1 and 100 (inclusive), provided as the second command-line argument. It represents 
the minimum percentage of sequences in which a _k-mer_ must be present. If it is not provided, the 
quorum is `100` (i.e. the _k-mer_ must be present in all sequences). A special flag "both" can be used 
as a third (or second, if no quorum is specified) command line argument. If this argument is passed, 
a _k-mer_ also counts as present in a sequence if its reverse complement occurs in that sequence. 
Positions of reverse complements are marked with -RC and only the canonical (lexicographically smaller 
of the two e.g. earliest in alphabetical order) form is displayed. Position such as 3-RC means that the 
reverse complementary sequence of that _k-mer_ is present (starting) at base 3 of that sequence. 
`--help` argument is also supported. If supplied, all other arguments will be ignored.

### Output:
#### A tab-separated table, written to standard output (STDOUT):
The first row is the header line, with the following columns: `k-mer`, `Length`, `Sequences`; 
`The name of each sequence` (in the same order as in the input file). The sequence name is the first word 
after '>' in each FASTA header line, so these must be unique.
Each following row represents one longest _k-mer_: 
- The _k-mer_ 
- Its length 
- Number of sequences in which it is present / total number of sequences (e.g. 2/3) 
- For each sequence, the starting position(s) of the _k-mer_ (or the reverse complementary) in that
sequence, separated by commas. If the _k-mer_ is absent from a sequence, `-` is written instead. Tied
_k-mers_ are sorted alphabetically.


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
$ python3 Guilherme_Teixeira_2024145911-Timofei_Filippov_2024136280-lcmer.py example.fasta
k-mer  Length  Sequences  seq_01  seq_02  seq_03
GATTACA  7  3/3  4,27  3  10
TTGACCG  7  3/3  21  12  1

$ python3 Guilherme_Teixeira_2024145911-Timofei_Filippov_2024136280-lcmer.py example.fasta 60
k-mer  Length  Sequences  seq_01  seq_02  seq_03
CCGATTACA  9  2/3  25  1  -

$ python3 Guilherme_Teixeira_2024145911-Timofei_Filippov_2024136280-lcmer.py example.fasta both
k-mer  Length  Sequences  seq_01  seq_02  seq_03
CGGTCAA  7  3/3  21-RC  12-RC  1-RC
GATTACA  7  3/3  4,27  3  10
```

## Contributors/Collaborators
[Guilherme Teixeira](https://github.com/GuilhermePintoTeixeira), [Timofei Filippov](https://github.com/monis-tf) 

[Francisco Pina-Martins](https://github.com/StuntsPT)(supervising professor)

## License
Longest common _k-mer_ parser for FASTA files - Reads a FASTA file and outputs a table with the longest _k-mer(s)_ present in at least a given percentage of sequences.

Copyright (C) 2026  Guilherme Teixeira and Timofei Filippov

This program is free software: you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

This program is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with this program.  If not, see <https://www.gnu.org/licenses/>.
