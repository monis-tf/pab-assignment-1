#Documentation

import sys

help_text = """To use, supply the path to the FASTA file,
and optionally a quorum between 1 and 100, like:

python3 Guilherme_Teixeira_2024145911-Timofei_Filippov_2024136280-lcmer.py example.fasta 
or
python3 Guilherme_Teixeira_2024145911-Timofei_Filippov_2024136280-lcmer.py  example.fasta 75

By default, a quorum of 100 is assumed (k-mers present in all sequences).

A special flag "both" can be used as a third command line argument.
In that case, reverse complementary sequences will also be searched.

Read more about this program here:
https://github.com/monis-tf/pab-assingment-1"""

verbose = 0

args_count = len(sys.argv)

if args_count == 1:
    print("Please, supply at least one argument (use --help for help).",
          file=sys.stderr)
    sys.exit(3)

elif args_count > 1:
    if "--help" in sys.argv:
        print(help_text)
        sys.exit()
        
    elif sys.argv[1].find(".fasta") != -1:
        target_file = sys.argv[1]

        if args_count > 2:
                
            if sys.argv[2].isnumeric():
                quorum_floor = int(sys.argv[2])
            elif sys.argv[2].replace('.', '', 1).isnumeric():
                quorum_floor = int(round(float(sys.argv[2]), 0))
            else:
                quorum_floor = 100
                
            if "both" in sys.argv:
                search_revcom = True
            else:
                search_revcom = False
                
        else:
            quorum_floor = 100
            search_revcom = False
            
        if quorum_floor < 0 or quorum_floor > 100:
            print(f"Invalid quorum '{quorum_floor}', quorum must be a number between 0 and 100 (inclusive).", file=sys.stderr)
            sys.exit(3)
        
    else:
        print(f"Unknown argument '{sys.argv[1]}', check your command.\nUse --help for help.", file=sys.stderr)
        sys.exit(3)
        
if verbose: print(f"File is: {target_file};\nQuorum is: {quorum_floor};\nWill search reverse complement? {search_revcom}.")