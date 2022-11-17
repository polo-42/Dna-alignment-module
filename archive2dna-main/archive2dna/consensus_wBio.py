from rapidfuzz import fuzz

import logging, sys, subprocess, os, statistics

def main():
    if len(sys.argv) > 1:
        FILENAME_IN = sys.argv[1]
        if len(sys.argv) > 2:
            FILENAME_OUT = sys.argv[2]
        else :
            FILENAME_OUT = FILENAME_IN

        with open(FILENAME_IN,"r") as filer:
            dna = filer.read().split("\n")
        new_dna = correction(dna)
        with open(FILENAME_OUT,"w") as filew:
            filew.write("\n".join(new_dna))
 
def grouping(data):
    """groups dna segments bases on their similarity"""
    logging.info("start : clustering dna")
    clusters = []
    for seq in data :
        is_grouped = False
        for clr in clusters:
            # similarity based on levenshtein distance
            if fuzz.ratio(seq,clr[0]) >= 85:
                clr.append(seq)
                is_grouped = True
                break
        if not is_grouped:
            clusters.append([seq])
    return clusters

def consensus(groups):
    """retrieve initial segments with a consensus based on an multiple alignment"""
    logging.info("start : retrieve data with consensus algorithm")
    corrected_segments = []
    pid = os.getpid()
    for gr in groups:
        # fasta formatting sequences
        sequences = [f'>{i}_id\n{seq}' for i, seq in enumerate(gr)]
        with open("temp/sequences.faa","w") as filew:
            filew.write("\n".join(sequences))

        # run muscle for multiple alignment
        muscle_cli = [
            "muscle/muscle5.1.linux_intel64",
            "--align",
            "temp/sequences.faa",
            "--output","temp/aligned.faa",
            "--quiet",
            ]
        # or clustalw
        clustalw_cli = [
            "clustalw/clustalw2",
            "-align",
            "-infile=temp/sequences.faa",
            "-outfile=temp/aligned.faa",
            "-quiet",
            "-output=PIR",
            "-gapopen=0.6"
        ]

        subprocess.run(muscle_cli)

        # read fasta output
        with open("temp/aligned.faa","r") as filer:
            lines = filer.read().split(">")
            # alignments = ["".join(line.split("id")[1:]).replace("\n","") for line in lines][1:]
            alignments = []
            for line in lines[1:]:
                data = line.split("\n")
                data = [d for d in data[1:] if d != "" and d != "*"]
                alignments.append("".join(data))

        # voting based on aligned sequences
        result = ""
        for i in range(len(alignments[0])):
            votes = {s:0 for s in "ATGC-"}
            for al in alignments: 
                votes[al[i]] += 1
            chosen = max(votes,key=votes.get)
            if chosen != '-':
                result += chosen

        corrected_segments.append(result)
    return corrected_segments
  

def correction(data):
    clusters = grouping(data)
    mean_len = statistics.mean([len(clr) for clr in clusters])
    new_dna = consensus([clr for clr in clusters if len(clr) >= mean_len/2])
    return new_dna
