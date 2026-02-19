# Picking Degenerate Primers
#### Video Demo:  https://youtu.be/Yjzp_eAMcW4
#### Description:
My project is designed to pick degenerate DNA primers for PCR assays, basing on the amino acid sequence of protein and the genetic code provided as arguments in the command line. It is a handy procedure related to various biological essays if the exact DNA sequence of the open reading frame (gene) is unknown. Primers are required for DNA-polymerases. Besides, they flank the sequence of interest and, therefore, define the product of PCR.
43
### Design Philosophy and Biological Context
In molecular biology, researchers often know the protein sequence of a gene but not its exact DNA sequence due to codon degeneracy (multiple DNA triplets can encode the same amino acid). Degenerate primers solve this by incorporating **IUPAC ambiguity codes** (like R for A/G, Y for C/T, N for any base) at variable positions, allowing a single primer mixture to match all possible DNA sequences that could encode the target protein segment. My program automates this design process, ensuring that primers are biologically valid (properly reverse‑complemented for PCR) and providing an estimate of their annealing temperature to guide experimental conditions.

### Algorithmic Choices
I chose to represent degenerate codons using **IUPAC symbols** rather than regular expressions with explicit alternation (e.g., `(A|G)`) because IUPAC notation is the standard in wet‑lab biology, is more compact, and is directly readable by oligonucleotide synthesis companies. The temperature calculation implements the **Wallace rule** (`Tm = 2×(A+T) + 4×(G+C)`) extended to degenerate bases by averaging the possible nucleotide compositions at each ambiguous position—a pragmatic simplification that gives a useful first approximation for PCR setup

### Files
- `project.py` – Main program containing all functions.
- `test_project.py` – Unit tests for `pick_f`, `pick_r`, and `temperature` functions.
- `gencode.json` – Example genetic code file (standard genetic code).
- `test.fasta` – Example amino acid sequence in FASTA format.
- `README.md` – This file.

There are 3 key functions (that are thoroughly tested via test_project.py) and 4 helper functions apart from the main function.

### Main function:
usage: project.py [-h] [-s S] [-e E] [-lf LF] [-lr LR] gencode fasta

positional arguments:
        gencode     JSON file with genetic code
        fasta       FASTA file with amino acid sequence

        options:
        -h, --help  show this help message and exit
        -s S        the start position of the forward primer
        -e E        the start position of the reverse primer
        -lf LF      the length of the forward primer
        -lr LR      the length of the reverse primer

### Key functions:

1) pick_f(seq, transdict, start, length) - picks a forward primer of length "length" starting with "start"-th position
2) pick_r(seq, transdict, end, length) - picks a reverse primer of length "length" starting with "end"-th position
3) temperature(primer) - calculates the annealing temperature of primer, using the Wallace rule

### Helper functions:

1) gencode_to_regex() - converts a genetic code provided by the user
    in the format "codons |-> aminoacids" to the format "aminoacids |-> degenerate codons", deriving regular expressions

    for example:
        {"UGG": 'W'} |-> {'W': "UGG"}

2) aa_to_deg_codon(aa_codons, l) - converts an aminoacid to the respective degenerative codon of the length "l", according to the degenerative genetic code obtained
3) read_fasta() - reads an aminoacid sequence provided in the fasta-file in a string
4) reverse(dict) - converts a dictionary of degenerative codons to a helper dictionary with reversed codons

### Example:

```bash
python project.py gencode.json test.fasta -s 1 -e 5 -lf 5 -lr 5
```

### Output:

Forward primer: ATGGAYGAYGAYATH, tm: 41.7

Reverse primer: DATRTCRTCRTCCAT, tm: 41.7

The annealing temperature is about 41.7 degrees Celsius
