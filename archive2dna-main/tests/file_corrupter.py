import random

def delete_lines(iterable, error_rate):
    return [el for el in iterable if random.random() > error_rate]

def inside_corruption(iterable, symbols, substitution_rate, insertion_rate=0.0, deletion_rate=0.0):    
    def corrupt(s):
        new_s = ""
        for el in s:
            rand = random.random()*100
            if rand > err_rate:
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

    err_rate = substitution_rate+insertion_rate+deletion_rate
    return [corrupt(s) for s in iterable]

def melange_lines(mutable_sequence):
    random.shuffle(mutable_sequence)
    return mutable_sequence

def dna_corruption(segments):
    segments = delete_lines(segments,0.01)
    segments = inside_corruption(segments,list("ATGC"),2.7/100,2.7/100,2.7/100)
    segments = melange_lines(segments)
    return segments