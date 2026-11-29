# Hints
- To read the FASTA file format, remember that you can distinguish between identifiers and sequences.
- If you are unfamiliar with command-line arguments, sys.argv will be helpful. Learn more about it [here](https://thelinuxcode.com/python-sys-argv/).
- The function sys.exit() will immediately terminate a program. Learn more about it [here](https://www.geeksforgeeks.org/python-exit-commands-quit-exit-sys-exit-and-os-_exit/).
- Everything in sys.argv is a string. Some string methods can tell you what kind of characters a string contains.
- Think carefully about which values of k you actually need to test, and in which order you should test them. Does your reasoning still hold when the quorum is below 100?
- Remember the set operations from class 03, and the dictionaries you have used to count things.
- Beware: str.find() only reports the first occurrence of a substring, and str.count() does not count overlapping occurrences (try "AAAA".count("AA")).
- Remember the Raytheon Patriot missile case? Computers do not always store numbers the way you write them on paper. Think about how you compare them.
- Be sure to test your code with multiple input scenarios, including edge cases such as multi-line sequences, mixed-case sequences, sequences of different lengths, files with a single sequence, and many different quorum values.


# Important Notes
- Please test your code thoroughly with at least 3-4 different inputs.
- Beware of “inspiration” from other people’s code. Each submission will be checked for plagiarism. Any evidence of such activities will result in a zero for both submissions, with no exceptions.
- Make sure you don't have AI agents do the assignment for you. It is unethical, you don't learn anything, and you will fail the assignment.
- Once the assignments are turned in, every group will have to "defend" their work. Both members of the group must be able to explain any part of the submitted code.
