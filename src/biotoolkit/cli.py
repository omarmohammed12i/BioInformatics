"""Command-line interface dispatching into the shared BioKit modules."""
import argparse
from pathlib import Path
from . import lab1_dna as l1,lab2_ops as l2,lab3_pdp_brute as l3,lab4_pdp_bb as l4
from . import lab5_motif_score as l5,lab6_motif_search as l6,lab7_rearrangements as l7
from .pipeline import run_pipeline
from .parallel import parallel_brute_force_pdp,parallel_brute_force_motif,parallel_bfs_distances

def _seqs(path): return list(l1.parse_fasta(Path(path).read_text(encoding="utf-8")).values())
def build_parser():
    p=argparse.ArgumentParser(prog="toolkit",description="BioKit bioinformatics tools");sub=p.add_subparsers(dest="command",required=True)
    f=sub.add_parser("fasta");f.add_argument("fasta");f.add_argument("--window",type=int)
    t=sub.add_parser("translate");t.add_argument("sequence")
    m=sub.add_parser("mutate");m.add_argument("original");m.add_argument("mutated")
    d=sub.add_parser("digest");d.add_argument("sequence");d.add_argument("enzyme");d.add_argument("--cut-offset",type=int,default=1)
    for name in ("pdp-brute","pdp-bb"):
        q=sub.add_parser(name);q.add_argument("distances",nargs="*",type=int);q.add_argument("--jobs",type=int,default=1)
    q=sub.add_parser("motif-score");q.add_argument("motifs",nargs="+")
    q=sub.add_parser("motif-search");q.add_argument("fasta",nargs="?");q.add_argument("--motif-len",type=int,default=4);q.add_argument("--jobs",type=int,default=1)
    q=sub.add_parser("reversals");q.add_argument("permutation",nargs="*",type=int);q.add_argument("--jobs",type=int,default=1)
    q=sub.add_parser("pancake");q.add_argument("permutation",nargs="+",type=int)
    q=sub.add_parser("pipeline");q.add_argument("--fasta",required=True);q.add_argument("--enzyme",required=True);q.add_argument("--cut-offset",type=int,default=1);q.add_argument("--motif-len",type=int,default=4);q.add_argument("--window",type=int,default=20);q.add_argument("--permutation",nargs="+",type=int);q.add_argument("--output",default="report.txt")
    return p
def main(argv=None):
    args=build_parser().parse_args(argv)
    try:
        if args.command=="fasta":
            recs=l1.parse_fasta(Path(args.fasta).read_text(encoding="utf-8"))
            for name,s in recs.items():
                print(f"{name}\tlength={len(s)}\tGC={l1.gc_content(s):.3f}")
                if args.window is not None: print(f"  GC window (0-based)={l1.most_gc_rich_window(s,args.window)}")
        elif args.command=="translate":
            mrna=l2.transcribe(args.sequence);print(f"mRNA: {mrna}\nprotein: {l2.translate(mrna)}")
        elif args.command=="mutate": print(l2.classify(args.original,args.mutated))
        elif args.command=="digest":
            sites=l1.find_sites(args.sequence,args.enzyme);frags=l2.digest(args.sequence,args.enzyme,args.cut_offset);print(f"positions (1-based): {sites}\nfragment lengths: {[len(x) for x in frags]}")
        elif args.command=="pdp-brute":
            distances=args.distances or [2,2,3,3,4,5,6,7,8,10]
            result=l3.brute_force_pdp(distances) if args.jobs==1 else parallel_brute_force_pdp(distances,args.jobs)
            print(result)
        elif args.command=="pdp-bb":
            sols,stats=l4.partial_digest(args.distances);print(f"solutions: {sols}\ncalls: {stats['calls']}\ntested: {stats['tested']}")
        elif args.command=="motif-score":
            print(f"profile: {l5.profile(args.motifs)}\nconsensus: {l5.consensus(args.motifs)}\nscore: {l5.score(args.motifs)}")
            p=l5.profile(args.motifs);print(f"information content: {[l5.info_content([p[b][i] for b in 'ACGT']) for i in range(len(args.motifs[0]))]}")
        elif args.command=="motif-search":
            fixture=Path(__file__).resolve().parent/"data"/"motif_example.txt"
            dna=_seqs(args.fasta) if args.fasta else list(l1.parse_fasta(fixture.read_text(encoding="utf-8")).values())
            result=l5.brute_force_motif(dna,args.motif_len) if args.jobs==1 else parallel_brute_force_motif(dna,args.motif_len,args.jobs)
            print(f"greedy: {l5.greedy_motif_search(dna,args.motif_len)}\nbrute force: {result}\nmedian: {l6.brute_force_median(dna,args.motif_len)}\nmedian BB: {l6.median_string_bb(dna,args.motif_len)}")
        elif args.command=="reversals":
            if not args.permutation:
                fixture=Path(__file__).resolve().parent/"data"/"permutation.txt"
                args.permutation=[int(x) for x in fixture.read_text(encoding="utf-8").split()]
            trace=l7.simple_reversal_sort(args.permutation)
            dists=l7.bfs_distances(len(args.permutation)) if args.jobs==1 else parallel_bfs_distances(len(args.permutation),jobs=args.jobs)
            print(f"trace: {trace}\ndistance: {dists[tuple(args.permutation)]}")
        elif args.command=="pancake": print(l7.pancake_sort(args.permutation))
        elif args.command=="pipeline":
            content=Path(args.fasta).read_text(encoding="utf-8")
            report=run_pipeline(content,args.enzyme,args.cut_offset,args.motif_len,args.window,tuple(args.permutation) if args.permutation else None,Path(args.fasta).name)
            Path(args.output).write_text(report,encoding="utf-8",newline="\n");print(report,end="")
    except (ValueError,TypeError,OSError) as e:
        print(f"error: {e}");return 2
    return 0
if __name__=="__main__":raise SystemExit(main())
