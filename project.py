import sys
import json
import argparse

parser = argparse.ArgumentParser()
parser.add_argument("gencode", help="JSON file with genetic code")
parser.add_argument("fasta", help="FASTA file with amino acid sequence")
parser.add_argument("-s", type=int, default=0,
                    help="the start position of the forward primer")
parser.add_argument("-e", type=int, default=0,
                    help="the start position of the reverse primer")
parser.add_argument("-lf", type=int, default=0,
                    help="the length of the forward primer")
parser.add_argument("-lr", type=int, default=0,
                    help="the length of the reverse primer")


def main(args):

    transform_f = gencode_to_regex()
    print(transform_f)
    transform_r = reverse(transform_f)
    aa_seq = read_fasta()
    fp = pick_f(aa_seq, transform_f, args.s, args.lf)
    rp = pick_r(aa_seq, transform_r, args.e, args.lr)
    tm = round((temperature(fp) + temperature(rp))/2, 1)
    print(f"Forward primer: {fp}, tm: {round(temperature(fp), 1)}")
    print(f"Reverse primer: {rp}, tm: {round(temperature(rp), 1)}")
    print(f"The annealing temperature is about {tm} degrees Celcius")


"""
gencode_to_regex() converts a genetic code provided by the user
in the format "codons |-> aninoacids" to the format "aminoacids |-> degenerate codons", deriving regular expressions

for example:
    {"UGG": 'W'} |-> {'W': "UGG"}
"""


def gencode_to_regex():

    try:
        l, regexes, patterns = 0, {}, set()
        with open(args.gencode, 'r') as f:
            code = json.load(f)
            code_rev = {}
            iupac_map = {
                frozenset('A'): 'A',
                frozenset('C'): 'C',
                frozenset('G'): 'G',
                frozenset('T'): 'T',
                frozenset("AG"): 'R',
                frozenset("CT"): 'Y',
                frozenset("AC"): 'M',
                frozenset("GT"): 'K',
                frozenset("AT"): 'W',
                frozenset("CG"): 'S',
                frozenset("CGT"): 'B',
                frozenset("AGT"): 'D',
                frozenset("ACT"): 'H',
                frozenset("ACG"): 'V',
                frozenset("ACGT"): 'N',
            }

            for k, v in code.items():
                code_rev.setdefault(v, []).append(k.replace('U', 'T'))
                l = len(k)

            for aa, codons in code_rev.items():
               patterns = aa_to_deg_codon(codons, l)
               regex = ''.join(iupac_map[frozenset(p)] for p in patterns)
               regexes[aa] = regex

            return regexes

    except (FileNotFoundError, IndexError):
        sys.exit("The file is not found")
    except json.JSONDecodeError:
        sys.exit("The file is not .json")
    except Exception:
        sys.exit("usage: project.py")



def pick_f(seq, transdict, start, length):

    primer = seq[(start - 1):(start - 1 + length)]
    dna_primer = []
    for i in range(length):
        dna_primer.append(transdict.get(primer[i], 'NNN'))

    return "".join(dna_primer)


def pick_r(seq, transdict, end, length):

    primer = seq[(end - length):end]
    dna_primer = []
    for i in range(length):
        dna_primer.append(transdict.get(primer[i], 'NNN'))

    return "".join(reversed(dna_primer))


def temperature(primer):
    min_at = 0
    min_gc = 0
    for base in primer:
        if base in 'AW':
            min_at += 1
        elif base in 'CS':
            min_gc += 1
        elif base in 'G':
            min_gc += 1
        elif base in 'T':
            min_at += 1
        elif base in 'Y':
            min_at += 0.5
            min_gc += 0.5
        elif base in 'R':
            min_at += 0.5
            min_gc += 0.5
        elif base in 'M':
            min_at += 0.5
            min_gc += 0.5
        elif base in 'K':
            min_at += 0.5
            min_gc += 0.5
        elif base in 'B':
            min_at += 1/3
            min_gc += 2/3
        elif base in 'D':
            min_at += 2/3
            min_gc += 1/3
        elif base in 'H':
            min_at += 2/3
            min_gc += 1/3
        elif base in 'V':
            min_at += 1/3
            min_gc += 2/3
        elif base == 'N':
            min_at += 0.5
            min_gc += 0.5

    tm = 2 * min_at + 4 * min_gc
    return tm


def aa_to_deg_codon(aa_codons, l):
    sets = [set() for p in range(l)]
    for codons in aa_codons:
        for i, nt in enumerate(codons):
            sets[i].add(nt)
    return sets


def read_fasta():
    try:
        if not (args.fasta.endswith('.fasta') or args.fasta.endswith('.fa')):
            sys.exit("The file is not .fasta/.fa")
        seq = ""
        with open(args.fasta, 'r') as f:
            lines = f.readlines()

        seq_lines = []
        for line in lines[1:]:
            line = line.strip()
            if line:
                seq_lines.append(line)


        seq = ''.join(seq_lines)

        if seq.endswith('*'):
            seq = seq[:-1]


        return seq
    except (FileNotFoundError, IndexError):
        sys.exit("The file is not found")
    except Exception:
        sys.exit("usage: project.py")


def reverse(dict):
    comp = {'A': 'T', 'T': 'A', 'C': 'G', 'G': 'C', 'N': 'N', 'R': 'Y', 'Y': 'R',
            'S': 'S', 'W': 'W', 'K': 'M', 'M': 'K', 'B': 'V', 'V': 'B',
            'D': 'H', 'H': 'D'}
    dict_rev = {}
    for k, v in dict.items():
        v_rev = ''.join(comp.get(base, 'N') for base in reversed(v))
        dict_rev[k] = v_rev

    return dict_rev

if __name__ == "__main__":
    args = parser.parse_args()
    main(args)
