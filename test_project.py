from project import pick_f, pick_r, temperature, reverse



dict = {'F': 'TTY', 'L': 'YTN', 'I': 'ATH', 'M': 'ATG', 'V': 'GTN', 'S': 'WSN', 'P': 'CCN',
        'T': 'ACN', 'A': 'GCN', 'Y': 'TAY', '*': 'TRR', 'H': 'CAY', 'Q': 'CAR', 'N': 'AAY', 'K': 'AAR', 'D': 'GAY', 'E': 'GAR',
        'C': 'TGY', 'W': 'TGG', 'R': 'MGN', 'G': 'GGN'}

def main():
    test_pick_f()
    test_temperature()
    test_pick_r()

def test_pick_f():
    assert pick_f("MDDDI", dict, 1, 5) == "ATGGAYGAYGAYATH"
    assert pick_f("CKAGFAG", dict, 1, 7) == "TGYAARGCNGGNTTYGCNGGN"
def test_temperature():
    assert round(temperature("TGYAARGCNGGNTTYGCNGGN"), 1) == 67.0
    assert round(temperature("DATRTCRTCRTCCAT"), 1) == 41.7
def test_pick_r():
    assert pick_r("MDDDI", reverse(dict), 5, 5) == "DATRTCRTCRTCCAT"
    assert pick_r("CKAGFAG", reverse(dict), 7, 7) == "NCCNGCRAANCCNGCYTTRCA"


if __name__ == "__main__":
    main()
