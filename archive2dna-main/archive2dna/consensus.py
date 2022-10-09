    
    ###########################
    ### Consensus algorithm ###
    ###########################

def grouping(is_near_func):
    def grouping_inner(data):
        groups = []
        i = 0
        for current_el in data :
            print("segment for grouping : ",i)
            i+=1
            is_grouped = False
            for group in groups :
                if is_near_func(current_el,group[0]):
                    group.append(current_el)
                    is_grouped = True
                    break
            if not is_grouped :
                groups.append([current_el])
        return groups
    return grouping_inner


def is_near(error_rate):
    def is_near_inner(iterable1, iterable2):
        if not isinstance(iterable1,type(iterable2)) or len(iterable1) != len(iterable2):
            return False
        threshold = 2 * len(iterable1) * error_rate // 100
        distance = 0
        for e1, e2 in zip(iterable1,iterable2) :
            if e1 != e2 :
                distance += 1
                if distance > threshold : 
                    return False       
        return True
    return is_near_inner

def voting(symbols) :

    class SegmentUtils:
        def __init__(self, data, trust_init, trust_incr, trust_decr) -> None:
            self.data = data
            self.len = len(data)
            self.trust = trust_init
            self.trust_incr = trust_incr
            self.trust_decr = trust_decr
            self.trust_min = 1
        
        def update_trust(self,idx_symbol,good_symbol) -> int:
            if self.has_symbol(idx_symbol,good_symbol):
                self.incr_trust(self.trust_incr)
                return True
            else :
                self.decr_trust(self.trust_decr)
                return False
        
        def has_symbol(self, idx_symbol, good_symbol) -> bool:
            return self.data[idx_symbol] == good_symbol
        
        def is_untrusty(self) -> bool:
            return self.trust < self.trust_min
        
        def decr_trust(self, trust_decr) -> int:
            self.trust -= trust_decr
            return self.trust
        
        def incr_trust(self, trust_incr) -> int:
            self.trust = self.trust + trust_incr % 101
            return self.trust
        
        def clone_w_insertion(self, idx_insertion, good_symbol) :
            new_data = [s for s in self.data]
            new_data.insert(idx_insertion, good_symbol)
            return SegmentUtils("".join(new_data),self.trust,self.trust_incr,self.trust_decr)
        
        def clone_w_deletion(self, idx_deletion) :
            new_data = [s for s in self.data]
            new_data.pop(idx_deletion)
            return SegmentUtils("".join(new_data),self.trust,self.trust_incr,self.trust_decr)

        

            
            
    def voting_inner(group):
        AUGMENTATION, DIMINUTION, INITIALISATION = (5,20,100)
        _group = []

        for element in group:
            _group.append(SegmentUtils(element,INITIALISATION,AUGMENTATION,DIMINUTION))
        
        counter = {symbol : 0 for symbol in symbols}
        result = ""
        for i in range(_group[0].len) :
            for segment in _group :
                counter[segment.data[i]] += 1

            good_symbol = max(counter, key=counter.get)
            result += good_symbol

            for j, segment in enumerate(_group) :
                segment.update_trust(i,good_symbol)
                if segment.is_untrusty():
                    _group.pop(j)
                elif not segment.has_symbol(i,good_symbol):
                    _group.append(segment.clone_w_insertion(i,good_symbol))
                    _group.append(segment.clone_w_deletion(i))

            for symbol in symbols : counter[symbol] = 0
        
        return result
    return voting_inner


def V2(dna):
    """Allows data to be retrieved using copies of the strands"""
   
    grouping_segments = grouping(is_near(20))
    voting_segments = voting(["A","T","G","C"])
    good_length = 208

    new_dna = []
    good_segments = list(filter(lambda segment : len(segment) == good_length, dna))
    groups = grouping_segments(good_segments)
    groups = list(filter(lambda group : len(group) > 1, groups)) # delete unique segment (that is far from all the others)
    print(len(groups))
    for group in groups :
        print(len(group))
        new_dna.append(voting_segments(group))
    return new_dna
    
""" def consensus3(self):
        THRESHOLD = 10

        def grouping(group, i):
            if len(group) < THRESHOLD:
                return group
            
            new_groups = []
            for el in group:
                fd_gr = False
                for gr in new_groups:
                    if el[-i] == gr[0][-i] :
                        gr.append(el)
                        fd_gr = True
                        break
                if not fd_gr :
                    new_groups.append([el])
                        
            for gr in new_groups:
                gr = grouping(gr,i+1)

            return new_groups"""

"""   
    def consensus1(self) -> None :

        def grouping_strands(data) -> dict:
            groups_fromidx = dict()

            for i in range(data.size[1]):
                current_column = data.getcolumn(i)
                
                current_idx = self.remove_idx_mask(current_column[
                self.dnecsi : self.dnecsi + self.dI
                ])
                current_idx = self.get_index(current_idx[: self.dI1])

                if current_idx in groups_fromidx:
                    groups_fromidx[current_idx].append(current_column)
                else :
                    groups_fromidx[current_idx] = [current_column]
            # filter strands that are added by errors
            # return {idx : strands for idx, strands in groups_fromidx.items() if len(strands) > 1} 
            return groups_fromidx
        
        def remove_nonmedian_strands(strands: list):
            sizes = [len(strand) for strand in strands]
            med = sorted(sizes)[len(sizes) // 2]
            return list(filter(lambda strand : len(strand) == med,strands))

        
        def voting(strands: list) -> list:
            size = len(strands[0])
            strand_corrected = array.array('b')

            for i in range(size):
                counter = {0 : 0, 1 : 0, 2 : 0, 3 : 0}
                for strand in strands :
                    counter[strand[i]] += 1
                strand_corrected.append(max(counter,key=counter.get))
            
            return strand_corrected

        all_strands = grouping_strands(self.data)
        threshold = len(all_strands)*1.5
        for idx, strands in all_strands.items() :
            if idx < threshold :
                new_strands = remove_nonmedian_strands(strands)
                self.data.setcolumn(idx,voting(new_strands))
"""

"""
def grouping(is_near_func):
    def grouping_inner(data):
        compteur = 0
        data = sorted(data)
        groups = [[data[0]]]
        for i, current_el in enumerate(data[1:]) :
            print(i)
            is_grouped = False
            for j in range(compteur, len(groups)):
                if is_near_func(current_el,groups[j][0]):
                    groups[j].append(current_el)
                    is_grouped = True
                    break

            if not is_grouped:
                for j in range(0, compteur):
                    if is_near_func(current_el,groups[j][0]):
                        groups[j].append(current_el)
                        is_grouped = True
                        break

            if not is_grouped :
                groups.append([current_el])
                compteur += 1
                
        return groups
    return grouping_inner
"""

"""
def voting(symbols) :
    def voting_inner(group):
        counter = {symbol : 0 for symbol in symbols}
        result = ""

        for i in range(len(group[0])) :
            for element in group :
                counter[element[i]] += 1
            result += max(counter, key=counter.get)
            for symbol in symbols :
                counter[symbol] = 0
        
        return result
    return voting_inner
"""