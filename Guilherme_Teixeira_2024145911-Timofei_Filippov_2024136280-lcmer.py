#Documentation

import sys

help_text = """To use, supply the path to the FASTA file,
and optionally a quorum between 1 and 100, like:

python3 Guilherme_Teixeira_2024145911-Timofei_Filippov_2024136280-lcmer.py example.fasta 
or
python3 Guilherme_Teixeira_2024145911-Timofei_Filippov_2024136280-lcmer.py  example.fasta 75

By default, a quorum of 100 is assumed (k-mers present in all sequences).

A special flag "both" can be used as a third command line argument.
In that case, reverse complementary k-mers will also be counted.

Read more about this program here:
https://github.com/monis-tf/pab-assingment-1"""

# # # default variables & verbose setting for troubleshooting
verbose = 1
quorum = 100
target_file = ""
search_revcom = False

# # # arguments parsing and validation
args_count = len(sys.argv)

if args_count == 1:
    print("Please, supply at least one argument (use --help for help).",
          file=sys.stderr)
    sys.exit(1)

elif args_count > 1:
    if "--help" in sys.argv:
        print(help_text)
        sys.exit()
        
    elif sys.argv[1].find(
        ".fa") != -1 or sys.argv[1].find(
            ".fna") != -1 or sys.argv[1].find(
                ".ffn") != -1 or sys.argv[1].find(
                    ".frn") != -1 or sys.argv[1].find(
                        ".mpfa") != -1: # gross validation of filename, using extensions from https://en.wikipedia.org/wiki/FASTA_format
        target_file = sys.argv[1]

        if args_count > 2:
                
            if sys.argv[2].isnumeric():
                quorum = int(sys.argv[2])
                
            elif sys.argv[2].replace(
                '.', '', 1
                ).replace(
                    ',', '', 1
                    ).isnumeric():
                print("Non-integer float values are not allowed!",
                      "See --help for more.",
                      file=sys.stderr)
                sys.exit(1)
                
            elif sys.argv[2] != "both":
                    print(f"Unrecognized argument '{sys.argv[2]}'.",
                          "Skipping.\n",
                          file=sys.stderr)

            if "both" in sys.argv:
                search_revcom = True
            
        if quorum < 1 or quorum > 100:
            print(f"Invalid quorum '{quorum}',",
                  "quorum must be an integer between 1 and 100 (inclusive).",
                  file=sys.stderr)
            sys.exit(1)
        
    else:
        print(f"Unrecognized argument '{sys.argv[1]}', check your command.\n",
              "Are you sure it's a FASTA file?",
              "Use --help for help.",
              file=sys.stderr)
        sys.exit(1)
        
if verbose: print(f" File is: {target_file};\n",
                  f"Quorum is: {quorum};\n",
                  f"Will search reverse complement? {search_revcom}.")

# # # file parsing
with open(target_file, encoding="utf-8", mode="r") as fasta:
    sequences = dict()
    
    for line in fasta:
        if line[0] == '>':
            seq_name = line[1:].removesuffix("\n").split(" ")[0]
            sequences[seq_name] = ""
            
        else:
            sequences[seq_name] += line.removesuffix("\n").upper()

if verbose: print("sequences:", sequences)

# # # file content validation
if len(sequences) < 2:
    print("The file contains less than 2 sequences!",
          "Impossible to count common k-mers. Aborting.",
          file=sys.stderr)
    sys.exit(1)

if len(sequences) == 2 and quorum != 100:
    print("The file only contains 2 sequences,",
          "so any quorum different from 100 won't allow for counting common k-mers.",
          "Set quorum to 100 or omit its value.",
          file=sys.stderr)
    sys.exit(1)

min_quorum = (2 * 100) // len(sequences) + ((2 * 100) % len(sequences) > 0)

# if (quorum / 100) * len(sequences) < 2: # alternative without min_quorum
if quorum < min_quorum:
    print("Quorum is too low and can be satisfied with a single sequence!",
          f"Increase to {min_quorum} or higher, or omit quorum value.",
          "See --help for more.",
          file=sys.stderr)
    sys.exit(1)


# # # reverse complement sequence building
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
    if verbose: print("Reverse complements:", sequences_RC)
    
# # # k-mers parsing
sequences_kmers = dict()

for name, seq in sequences.items():
    kmers = []
    
    for k in range(len(seq)):
        kmers.append(seq[k])
        if search_revcom: kmers.append(sequences_RC[name][k])
        
        for i in range(k):
            uptokmer = seq[k - i - 1:k + 1]
            kmers.append(uptokmer)
            
            if search_revcom:
                uptokmer_RC = sequences_RC[name][k - i - 1:k + 1]
                kmers.append(uptokmer_RC)
                
    sequences_kmers[name] = kmers

if verbose: print("k-mers:", sequences_kmers)

# # # common k-mers counting
