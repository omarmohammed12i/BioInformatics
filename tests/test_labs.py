import sys
from pathlib import Path
from collections import Counter
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
import unittest
from biotoolkit import lab1_dna as d,lab2_ops as o,lab3_pdp_brute as b,lab4_pdp_bb as bb
from biotoolkit import lab5_motif_score as ms,lab6_motif_search as mt,lab7_rearrangements as r

class Lab1Tests(unittest.TestCase):
    def test_dna_basics(self):
        self.assertEqual(d.complement("atgcgttagc"),"TACGCAATCG")
        self.assertEqual(d.reverse_complement("ATGCGTTAGC"),"GCTAACGCAT")
        self.assertAlmostEqual(d.gc_content("ATGCGTTAGC"),.5)
        self.assertEqual(d.hydrogen_bonds("GATTACA"),16)
        self.assertTrue(d.is_palindromic_site("GAATTC"))
        self.assertEqual(d.find_sites("AAAAA","AAA"),[1,2,3])
        self.assertEqual(d.most_gc_rich_window("ATGCGTTAGC",4),(1,"TGCG",.75))
        self.assertEqual(d.gc_content(""),0.0)
    def test_fasta_and_validation(self):
        self.assertEqual(d.parse_fasta(">x description\natgc\nGT\n>y\n"),{"x":"ATGCGT","y":""})
        for text in ("ACG\n>x\nA",">x\nA\n>x\nT",">x\nAN"):
            with self.assertRaises(ValueError):d.parse_fasta(text)
        with self.assertRaises(ValueError):d.most_gc_rich_window("ACGT",5)
        self.assertEqual(d.storage_mb(3_100_000_000),775.0)
class Lab2Tests(unittest.TestCase):
    def test_ops(self):
        self.assertEqual(o.transcribe("atgc"),"AUGC")
        self.assertEqual(o.translate("AUGUUUGGCAAAUGA"),"MFGK")
        self.assertEqual(o.translate("CCCAUGAA"),"M")
        self.assertEqual(o.classify("ATG GCT TAA".replace(" ",""),"ATG GCT TAA".replace(" ","")),"Silent")
        self.assertEqual(o.pcr_copies(30),1073741824.0)
        self.assertEqual(o.cycles_needed(1_000_000),20)
        self.assertEqual([len(x) for x in o.digest("TTGAATTCAAGGGAATTCCCT","GAATTC",1)],[3,10,8])
        self.assertEqual(o.digest("AAAA","GAATTC",1),["AAAA"])
        self.assertEqual(o.digest("","GAATTC",1),[])
        self.assertEqual(o.translate("") ,"")
        with self.assertRaises(ValueError):o.digest("AAAA","GAATTC",0)
        with self.assertRaises(ValueError):o.transcribe("ATGN")
    def test_mutation_categories(self):
        self.assertEqual(o.classify("ATGGCTTGGGACTAA","ATGGCTTGGGACTAA"),"Silent")
        self.assertEqual(o.classify("ATGGCTTGGGACTAA","ATGGCTTGGGACTAA"[:9]+"TAA"),"Nonsense")
        self.assertEqual(o.classify("ATGGCTTGGGACTAA","ATGGCTTGGGACTAA"[:6]+"AAA"+"TAA"),"Missense")
        self.assertEqual(o.classify("ATGGCTTGGGACTAA","ATGGCTTGGGACTAA"+"A"),"Frameshift")
class Lab3Tests(unittest.TestCase):
    def test_pdp(self):
        self.assertEqual(sorted(b.delta_multiset([0,3,5,9]).elements()),[2,3,4,5,6,9])
        self.assertEqual(b.n_from_len(10),5);self.assertIsNone(b.n_from_len(5))
        self.assertEqual(b.brute_force_pdp([2,2,3,3,4,5,6,7,8,10]),[[0,2,4,7,10],[0,3,6,8,10]])
        self.assertEqual(b.mirror([0,2,4]),[0,2,4]);self.assertEqual(b.brute_force_pdp([]),[])
        self.assertEqual(b.brute_force_pdp([1,2,4,5,7]),[])
class Lab4Tests(unittest.TestCase):
    def test_branch_bound(self):
        self.assertEqual(bb.partial_digest([2,2,3,3,4,5,6,7,8,10]),([[0,2,4,7,10],[0,3,6,8,10]],{"calls":7,"tested":10}))
        self.assertEqual(bb.partial_digest([]),([],{"calls":0,"tested":0}))
        with self.assertRaises(ValueError):bb.partial_digest(Counter({2:-1}))
        self.assertEqual(bb.spdp([2,4,5,9,10,12],[2,2,5,5]),(14,[(2,12),(4,10),(5,9)],[[0,2,4,9,14],[0,5,10,12,14]]))
class Lab5Tests(unittest.TestCase):
    def test_scoring_and_search(self):
        sites=["AGGTACTT","CCATACGT","ACGTTAGT","ACGTCCAT","CCGTACGG"]
        self.assertEqual(ms.consensus(sites),"ACGTACGT");self.assertEqual(ms.score(sites),30)
        self.assertEqual(ms.profile(["ACGT","ACCT","TCGT","ACGA"]),{"A":[3,0,0,1],"C":[0,4,1,0],"G":[0,0,3,0],"T":[1,0,0,3]})
        self.assertAlmostEqual(ms.info_content([3,1,1,0]),.629,places=3)
        self.assertEqual(ms.consensus_score(["AACGTT","TACGTA"],(2,2),4),8)
        small=["GGCACGTCAATA","CGGTTCAATGCC","CTACTGCATGCT","CTTGTGGTTCAT"]
        self.assertEqual(ms.brute_force_motif(small,4),((6,4,5,8),14))
        self.assertEqual(ms.score(ms.greedy_motif_search(small,4)),13)
        with self.assertRaises(ValueError):ms.profile([])
class Lab6Tests(unittest.TestCase):
    def test_median(self):
        self.assertEqual(mt.hamming("GATTACA","GACTATA"),2)
        sample=["ACGTTTGACCGA","TTACGTAGGCAT","GGACGTCTATTC","CCATACGTAGGA"]
        self.assertEqual(mt.brute_force_median(sample,4),("ACGT",0))
        self.assertEqual(mt.nearest_windows("ACGT",sample),[1,3,3,5])
        self.assertEqual(mt.median_string_bb(sample,4),("ACGT",0,33,4))
        with self.assertRaises(ValueError):mt.hamming("AA","A")
        with self.assertRaises(ValueError):mt.brute_force_median(["AC"],3)
class Lab7Tests(unittest.TestCase):
    def test_rearrangements(self):
        self.assertEqual(r.reverse((1,2,3,4),2,4),(1,4,3,2))
        p=(6,1,2,3,4,5);self.assertEqual(len(r.simple_reversal_sort(p)),5)
        self.assertEqual(r.bfs_distances(6)[p],2)
        self.assertEqual(r.bfs_distances(1),{(1,):0})
        self.assertEqual(r.pancake_sort((3,1,4,2)),[3,4,2,3])
        self.assertEqual(r.pancake_sort((1,)),[])
        with self.assertRaises(ValueError):r.simple_reversal_sort((1,1))
if __name__=="__main__":unittest.main()
