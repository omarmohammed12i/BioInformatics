import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
import unittest
from biotoolkit.lab3_pdp_brute import brute_force_pdp
from biotoolkit.lab5_motif_score import brute_force_motif
from biotoolkit.lab7_rearrangements import bfs_distances
from biotoolkit.parallel import parallel_brute_force_pdp,parallel_brute_force_motif,parallel_bfs_distances

class ParallelParityTests(unittest.TestCase):
    def test_pdp_parity_worker_counts(self):
        data=[2,2,3,3,4,5,6,7,8,10];expected=brute_force_pdp(data)
        for jobs in (1,2,4,8):self.assertEqual(parallel_brute_force_pdp(data,jobs),expected)
    def test_motif_parity_worker_counts_and_ties(self):
        dna=["GGCACGTCAATA","CGGTTCAATGCC","CTACTGCATGCT","CTTGTGGTTCAT"]
        expected=brute_force_motif(dna,4)
        self.assertEqual(expected,((6,4,5,8),14))
        for jobs in (1,2,4,8):self.assertEqual(parallel_brute_force_motif(dna,4,jobs),expected)
    def test_bfs_parity_worker_counts(self):
        expected=bfs_distances(5)
        for jobs in (1,2,4,8):self.assertEqual(parallel_bfs_distances(5,jobs=jobs),expected)
    def test_invalid_worker_counts(self):
        for fn,args in ((parallel_brute_force_pdp,([1],0)),(parallel_brute_force_motif,(["ACGT"],2,-1)),(parallel_bfs_distances,(3,False,True))):
            with self.assertRaises(ValueError):fn(*args)
if __name__=="__main__":unittest.main()
