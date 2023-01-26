from rapidfuzz import fuzz
import logging, sys, subprocess, os, statistics, random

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
    if mean_len < 2 : return [gr[0] for gr in groups] # for the program to work without copies
    new_dna = consensus([gr for gr in groups if len(gr) >= mean_len/2])
    return new_dna


def delete_lines(iterable, error_rate):
    return [el for el in iterable if random.random() > error_rate]

def inside_corruption(iterable, symbols, substitution_rate, insertion_rate=0.0, deletion_rate=0.0):    
    def corrupt(s):
        new_s = ""
        for el in s:
            rand = random.random()*100
            if rand > total_err_rate:
                new_s += el
            if rand < substitution_rate:
                _symbols = symbols.copy()
                _symbols.remove(el)
                new_s += random.choice(_symbols)
            elif rand < substitution_rate+insertion_rate:
                new_s += el
                new_s += random.choice(symbols)  
            else:
                pass 
                    
        return new_s

    total_err_rate = substitution_rate+insertion_rate+deletion_rate
    return [corrupt(s) for s in iterable]

def melange_lines(mutable_sequence):
    random.shuffle(mutable_sequence)
    return mutable_sequence

def dna_corruption(segments, error_rate = 0.5):
    segments = delete_lines(segments,error_rate/10)
    segments = inside_corruption(segments,list("ATGC"),error_rate/100,error_rate/100,error_rate/100)
    segments = melange_lines(segments)
    return segments

def compare(dna1,dna2,dna1_name="dna1",dna2_name="dna2"):
    size1 = len(dna1)
    size2 = len(dna2)
    similar_n = 0
    
    similar_n = len([1 for s1, s2 in zip(sorted(dna1),sorted(dna2)) if s1 == s2 ]) 
    
    paired_segments = grouping(dna1+dna2)
    similarities = [fuzz.ratio(gr[0],gr[1]) for gr in paired_segments if len(gr) == 2]
    mean_similarity = statistics.mean(similarities)
    
    if similar_n == size1 and similar_n == size2 : output = "Inferred and initial dna are exactly the same"
    else : output = "Inferred and initial dna are not exactly the same"

    return {
            "Number of segments": {
                dna1_name: str(size1),
                dna2_name: str(size2),
            },
            f'For {len(similarities)} segments compared the ratio of similarities': mean_similarity,
            "Result" : output} 