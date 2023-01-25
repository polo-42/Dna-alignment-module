from rapidfuzz import fuzz
import logging, sys, subprocess, os, statistics

def main():
    # to test outside archive2dna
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
    """groups segments according to their similarity"""
    logging.info("start : grouping segments (consensus)")
    groups = []
    for seq in data :
        is_grouped = False
        for gr in groups:
            # similarity calculated with levenshtein distance
            if fuzz.ratio(seq,gr[0]) >= 85:
                gr.append(seq)
                is_grouped = True
                break
        if not is_grouped:
            groups.append([seq])
    return groups

def consensus(groups):
    """find the initial segments by comparing them"""
    logging.info("start : comparing segments (consensus)")
    corrected_segments = []
    # create a temporary folder
    if (not os.path.exists("temp")) : os.mkdir("temp")
    for gr in groups:
        # format segments in fasta
        segments = [f'>{i}_id\n{seq}' for i, seq in enumerate(gr)]
        with open("temp/segments.faa","w") as filew:
            filew.write("\n".join(segments))

        # run clustalw for multiple alignment
        clustalw_cli = [
            "clustalw/clustalw2",
            "-align",
            "-infile=temp/segments.faa",
            "-outfile=temp/aligned.faa",
            "-quiet",
            "-output=PIR",
            "-gapopen=0.6"
        ]

        with open(os.devnull, 'wb') as filew :
            subprocess.run(clustalw_cli,stdout=filew)

        # read the alignment output
        with open("temp/aligned.faa","r") as filer:
            lines = filer.read().split(">")
            alignments = []
            for line in lines[1:]:
                data = line.split("\n")
                data = [d for d in data[1:] if d != "" and d != "*"]
                alignments.append("".join(data))

        # vote with aligned segments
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
    """correction of errors based on the comparison of copies (consensus)"""
    groups = grouping(data)
    mean_len = statistics.mean([len(gr) for gr in groups])
    if mean_len <= 5 : return data # for the program to work without copies
    new_dna = consensus([gr for gr in groups if len(gr) >= mean_len/2])
    return new_dna