import sys
import math

help_text = """To use, supply the path to the FASTA file,
and optionally a quorum between 1 and 100, like:

python3 Guilherme_Teixeira_2024145911-Timofei_Filippov_2024136280-lcmer.py example.fasta 
or
python3 Guilherme_Teixeira_2024145911-Timofei_Filippov_2024136280-lcmer.py  example.fasta 75

By default, a quorum of 100 is assumed (k-mers present in all sequences).

A special flag "both" can be used as a third command line argument.
In that case, reverse complementary k-mers will also be counted,
their positions will be marked with -RC.

Read more about this program here:
https://github.com/monis-tf/pab-assingment-1"""

verbose = 1 # for troubleshooting only
quorum = 100
target_file = ""
search_revcom = False

# # # arguments parsing and validation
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
                  f"Will search reverse complement? {search_revcom}.")

with open(target_file, encoding="utf-8", mode="r") as fasta:
    sequences = dict()
    
    for line in fasta:
        if line[0] == '>':
            seq_name = line[1:].removesuffix("\n").split()[0]
            sequences[seq_name] = ""
            
        else:
            sequences[seq_name] += line.removesuffix("\n").upper()

if verbose: print("sequences:", sequences)

if len(sequences) < 2:
    print("The file contains less than 2 sequences!",
          "Impossible to count common k-mers. Aborting.",
          file=sys.stderr)
    sys.exit(1)

if len(sequences) == 2 and quorum != 100:
    print("The file only contains 2 sequences,",
          "any quorum different from 100 won't allow for counting common k-mers.",
          "Set quorum to 100 or omit its value.",
          file=sys.stderr)
    sys.exit(1)

min_quorum = math.ceil((2 * 100) / len(sequences))

if quorum < min_quorum:
    print("Quorum is too low and can be satisfied with a single sequence!",
          f"Increase to {min_quorum} or higher, or omit quorum value.",
          file=sys.stderr)
    sys.exit(1)


if search_revcom:
    tr_complementary = str.maketrans(
        {"A":"T",
         "T":"A",
         "G":"C",
         "C":"G"})
    sequences_RC = dict()
    for name, seq in sequences.items():
        sequences_RC[name] = seq.translate(
            tr_complementary)[::-1]
    if verbose: print("reverse complements:", sequences_RC)
    
kmers_in_seqs = dict()
# sequences_uniques = dict()

for name, seq in sequences.items():
    kmers = set()
#     uniques = set()
    
    for k in range(1, len(seq) + 1):        
        for i in range(k):
            # apagar:
            ## k starts at 1 and i at 0, finishes with k equal to the
            ## length of the sequence and i one smaller.
            kmer = seq[i:k]
            position = str(i + 1)
#             kmers.add((position, kmer))
            
            if kmer not in kmers_in_seqs:
                kmers_in_seqs[kmer] = dict()
            if name not in kmers_in_seqs[kmer]:
                kmers_in_seqs[kmer][name] = set()
            
            kmers_in_seqs[kmer][name].add(position)
            
            if search_revcom:
                kmer = sequences_RC[name][i:k]
                position = f"{i + i}-RC"
                
                if kmer not in kmers_in_seqs:
                    kmers_in_seqs[kmer] = dict()
                if name not in kmers_in_seqs[kmer]:
                    kmers_in_seqs[kmer][name] = set()
                
                kmers_in_seqs[kmer][name].add(position)

#     sequences_kmers[name] = kmers
#     sequences_uniques[name] = uniques

# if verbose: print("k-mers:", kmers_in_seqs)

common_kmers = set()

for kmer in kmers_in_seqs:
    seq_cnt = len(kmers_in_seqs[kmer])
    min_seq_cnt = math.floor((quorum / 100) * len(sequences))
    if seq_cnt >= min_seq_cnt:
        common_kmers.add(kmer)
        
longest_kmers = []
for kmer in common_kmers:
    if len(kmer) == len(max(common_kmers)):
        longest_kmers.append((kmer, kmers_in_seqs[kmer]))
        
longest_kmers.sort()
if verbose: print("\ncommon k-mers:", common_kmers,
                  "\n\nlongest k-mers:", longest_kmers)