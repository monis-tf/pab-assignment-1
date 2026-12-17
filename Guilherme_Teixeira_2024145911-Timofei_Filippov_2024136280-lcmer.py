# LICENSE
# 
# Longest common k-mer parser for FASTA files - Reads a FASTA file and outputs a table with the longest k-mer(s) present in at least a given percentage of sequences.
# 
# Copyright (C) 2026 Guilherme Teixeira and Timofei Filippov
# 
# This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
# 
# This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
# 
# You should have received a copy of the GNU General Public License along with this program. If not, see https://www.gnu.org/licenses/.

import sys
import math
from copy import deepcopy

help_text = """To use, supply the path to the FASTA file,
and optionally a whole quorum between 1 and 100, like:

python3 Guilherme_Teixeira_2024145911-Timofei_Filippov_2024136280-lcmer.py example.fasta 
or
python3 Guilherme_Teixeira_2024145911-Timofei_Filippov_2024136280-lcmer.py  example.fasta 75

By default, a quorum of 100 is assumed (k-mers present in all sequences).

A special flag "both" can be used as a third command line argument.
If passed, reverse complementary sequences of k-mers will also be
counted and their positions will be marked with -RC.

Read more about this program here:
https://github.com/monis-tf/pab-assingment-1"""

verbose = 0 # for troubleshooting only
quorum = 100
search_revcom = False

args_count = len(sys.argv)

if args_count > 1:
    if "--help" in sys.argv:
        print(help_text)
        sys.exit()
        
    else:
        target_file = sys.argv[1]

        if args_count > 2:
                
            if sys.argv[2].isnumeric():
                quorum = int(sys.argv[2])
                                
            elif sys.argv[2] != "both":
                    print(f"Unrecognized argument '{sys.argv[2]}'.",
                          "Keep in mind that quorum must be an integer.",
                          file=sys.stderr)
                    sys.exit(1)

            if "both" in sys.argv:
                search_revcom = True
            
        if quorum < 1 or quorum > 100:
            print(f"Invalid quorum '{quorum}',",
                  "quorum must be an integer between 1 and 100 (inclusive).",
                  file=sys.stderr)
            sys.exit(1)
                
else:
    print("Please, supply at least one argument (use --help for help).",
          file=sys.stderr)
    sys.exit(1)

if verbose: print(f" File is: {target_file};\n",
                  f"Quorum is: {quorum};\n",
                  f"Will search reverse complement? {search_revcom}.\n")

with open(target_file, encoding="utf-8", mode="r") as fasta:
    sequences = dict()
    
    for line in fasta:
        if line[0] == '>':
            seq_name = line[1:].removesuffix("\n").split()[0]
            sequences[seq_name] = ""
            
        else:
            if not line.strip(): continue
            # concatenates to the string previously stored with that key
            sequences[seq_name] += line.removesuffix("\n").upper()

if verbose: print("sequences:", sequences)

seq_count = len(sequences)

if seq_count < 2:
    print("The file contains less than 2 sequences!",
          "Impossible to count common k-mers. Aborting.",
          file=sys.stderr)
    sys.exit(1)

if seq_count == 2 and quorum != 100:
    print("The file only contains 2 sequences,",
          "any quorum different from 100 won't allow for counting common k-mers.",
          "Set quorum to 100 or omit its value.",
          file=sys.stderr)
    sys.exit(1)

min_quorum = math.ceil(100 / seq_count)

if quorum < min_quorum:
    print("Quorum is too low and may be satisfied with a single sequence!",
          f"Increase to {min_quorum} or higher, or omit quorum value.",
          file=sys.stderr)
    sys.exit(1)

min_seq_cnt = math.ceil(quorum * seq_count / 100)
lengths = []

for seq in sequences.values():
    lengths.append(len(seq))
lengths.sort(reverse=True)
print(lengths)
max_k = max(lengths[min_seq_cnt - 1:])
min_k = 1

for k in range(max_k, min_k - 1, -1):
    if verbose > 1: print(f"Testing k = {k}")
    kmers_in_seqs = dict()
    for name, seq in sequences.items():
        if verbose > 1: print("------", name, '------\n')
        for i in range(len(seq) - k + 1):
            kmer = seq[i:k + i]
            position = str(i + 1)
            if verbose > 1: print(
                f"{seq}\n{(int(position) - 1) * ' '}{kmer} {position} \n")
            if kmer not in kmers_in_seqs:
                kmers_in_seqs[kmer] = dict()
            if name not in kmers_in_seqs[kmer]:
                kmers_in_seqs[kmer][name] = position
            else:
                kmers_in_seqs[kmer][name] += f",{position}"

    if search_revcom:
        kmers_seqs_fwo = deepcopy(kmers_in_seqs)
        tr_complementary = str.maketrans(
        {"A":"T",
        "T":"A",
        "G":"C",
        "C":"G"})

        for kmer, seqs in kmers_seqs_fwo.items():
            kmer_rc = kmer.translate(tr_complementary)[::-1]
            if kmer_rc not in kmers_seqs_fwo:
                kmers_in_seqs[kmer_rc] = dict()
            for name in seqs:
                for pos in seqs[name].split(','):
                    if name in kmers_in_seqs[kmer_rc]:
                        kmers_in_seqs[kmer_rc][name] += f",{pos}-RC"
                    else:
                        kmers_in_seqs[kmer_rc][name] = f"{pos}-RC"
        kmers_seqs_fwo = None
    
    brk = False
    for seqs in kmers_in_seqs.values():
        if len(seqs) >= min_seq_cnt:
            brk = True
    if brk: break

if search_revcom:
    non_canonical = set()
    for kmer in kmers_in_seqs:
        kmer_rc = kmer.translate(tr_complementary)[::-1]
        if kmer_rc > kmer:
            non_canonical.add(kmer_rc)
    for kmer in non_canonical:
        kmers_in_seqs.pop(kmer)
                
if verbose > 1: print("k-mers:", kmers_in_seqs)

common_kmers = set()

for kmer, seqs in kmers_in_seqs.items():
    if len(seqs) >= min_seq_cnt:
        common_kmers.add(kmer)

longest_kmers = []

if common_kmers:
    longest = len(max(common_kmers, key=len))
    for kmer in common_kmers:
        if len(kmer) == longest:
            longest_kmers.append((kmer, kmers_in_seqs[kmer]))
            
else: # empty set is falsy
    print("No k-mers met the quorum.",
          file=sys.stderr)
    sys.exit(1)

longest_kmers.sort()

if verbose: print("\ncommon k-mers:", common_kmers,
                  "\n\nlongest k-mers:", longest_kmers,
                  '\n')

output = []
headers = ['k-mer', 'Length', 'Sequences']

for name in sequences:
    headers.append(name)

output.append('\t'.join(headers))

for kmer, seq_pos in longest_kmers:
    line_contents = [kmer,
                     str(len(kmer)),
                     str(len(seq_pos)) + '/' + str(seq_count)]
    for name in sequences:
        if name in seq_pos:
            line_contents.append(seq_pos[name])
        else:
            line_contents.append('-')
            
    output.append("\t".join(line_contents))
    
print("\n".join(output))