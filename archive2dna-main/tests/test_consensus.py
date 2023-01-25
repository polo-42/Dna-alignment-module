from unittest import TestCase
import os

from archive2dna import consensus
from . import file_corrupter
from archive2dna import dna
from archive2dna import package

# directories setup
test_package = "tests/data/aip_olos.zip"
test_package2 = "tests/data/aip_matterhorn.zip"
test_package = test_package.replace("/", os.sep)
test_tmp_dir = "tests/tmp/"
test_tmp_dir = test_tmp_dir.replace("/", os.sep)
test_dna_tmp = test_tmp_dir + "dna.txt"
test_aip_tmp = test_tmp_dir + "aip.zip"
logging_file = test_tmp_dir + "tests.log"

class TestConsensus(TestCase):
    def __encoding(self):
        # from bytes to DNA
        with open(test_package, "rb") as f:
            binary_data = f.read()
        c = package.Container(package_id=None, logging_file=logging_file)
        c.load_binary(binary_data)
        c.create_logical_redundancy()
        c.convert_to_dna()
        text = c.write_dna()
        with open(test_dna_tmp, "w") as f:
            f.write(text)

    def __test_consensus(self, error_rate):
        
        self.__encoding()

        with open(test_dna_tmp, "r") as f:
            initial_copy = f.read().split("\n")
        
        dna_segments = []
        for _ in range(10*error_rate) : 
            dna_segments += initial_copy
        
        dna_segments = file_corrupter.dna_corruption(dna_segments,error_rate)

        # testing the algorithm
        dna_segments = consensus.correction(dna_segments)

        self.assertListEqual(sorted(dna_segments),sorted(initial_copy))

    def test_consensus1(self):
        self.__test_consensus(1)
    
    def test_consensus2(self):
        self.__test_consensus(2)
    
    def test_consensus3(self):
        self.__test_consensus(3)