"""Safe allowlisted BioKit interactive REPL; expressions never use eval/exec."""
import ast
import shlex
from pathlib import Path
from . import lab1_dna as l1,lab2_ops as l2,lab3_pdp_brute as l3,lab4_pdp_bb as l4
from . import lab5_motif_score as l5,lab6_motif_search as l6,lab7_rearrangements as l7
from .pipeline import run_pipeline

FUNCTIONS={}
for module in (l1,l2,l3,l4,l5,l6,l7):
    for name in dir(module):
        obj=getattr(module,name)
        if not name.startswith("_") and callable(obj) and getattr(obj,"__module__","")==module.__name__:FUNCTIONS[name]=obj
FUNCTIONS["run_pipeline"]=run_pipeline
def _eval(node,variables):
    if isinstance(node,ast.Constant) and (node.value is None or isinstance(node.value,(str,int,float,bool))):return node.value
    if isinstance(node,ast.Name):
        if node.id in variables:return variables[node.id]
        raise ValueError(f"unknown name '{node.id}'")
    if isinstance(node,ast.List):return [_eval(x,variables) for x in node.elts]
    if isinstance(node,ast.Tuple):return tuple(_eval(x,variables) for x in node.elts)
    if isinstance(node,ast.Call) and isinstance(node.func,ast.Name) and not node.keywords:
        fn=FUNCTIONS.get(node.func.id)
        if fn is None:raise ValueError(f"unknown function '{node.func.id}'")
        return fn(*[_eval(x,variables) for x in node.args])
    raise ValueError("unsupported expression; use literals, variables, or registered function calls")
def evaluate(expression,variables):return _eval(ast.parse(expression,mode="eval").body,variables)
def main():
    variables={}
    print("BioKit REPL. Type help for commands, quit to exit.")
    while True:
        try:line=input("biotoolkit> ").strip()
        except (EOFError,KeyboardInterrupt):print();return
        if not line:continue
        try:
            if line=="quit":return
            if line=="ls":print(" ".join(sorted(variables)) or "(no variables)");continue
            if line=="help":
                print("help [name] | ls | set name = expression | registered function calls | quit")
                print("pipeline <fasta-file> <enzyme> [--cut-offset N] [--motif-len N] [--window N] writes report.txt")
                print("functions: "+", ".join(sorted(FUNCTIONS)));continue
            if line.startswith("help "):
                name=line[5:].strip();fn=FUNCTIONS.get(name)
                if fn is None:print(f"error: unknown command '{name}'. try 'help'.")
                else:print(f"{name}{__import__('inspect').signature(fn)}\n{fn.__doc__ or ''}")
                continue
            if line.isidentifier() and line not in variables and line not in FUNCTIONS and line!="pipeline":
                print(f"error: unknown command '{line}'. try 'help'.");continue
            if line=="pipeline" or line.startswith("pipeline "):
                tokens=shlex.split(line)
                if len(tokens)<3:raise ValueError("use: pipeline <fasta-file> <enzyme> [--cut-offset N] [--motif-len N] [--window N]")
                fasta_path=Path(tokens[1]);enzyme=tokens[2];options={"--cut-offset":1,"--motif-len":4,"--window":20};i=3
                while i<len(tokens):
                    key=tokens[i]
                    if key not in options or i+1>=len(tokens):raise ValueError(f"invalid pipeline option: {key}")
                    try:options[key]=int(tokens[i+1])
                    except ValueError as e:raise ValueError(f"{key} must be an integer") from e
                    i+=2
                fasta_text=fasta_path.read_text(encoding="utf-8")
                report=run_pipeline(fasta_text,enzyme,options["--cut-offset"],options["--motif-len"],options["--window"],None,fasta_path.name)
                Path("report.txt").write_text(report,encoding="utf-8",newline="\n");print(report,end="");continue
            if line.startswith("set "):
                left,sep,right=line[4:].partition("=")
                name=left.strip()
                if not sep or not name.isidentifier() or name in FUNCTIONS:raise ValueError("use: set name = expression")
                variables[name]=evaluate(right.strip(),variables);print(repr(variables[name]));continue
            if "=" in line:raise ValueError("use 'set name = expression' for assignments")
            print(repr(evaluate(line,variables)))
        except (ValueError,TypeError,SyntaxError,ZeroDivisionError,OSError) as e:print(f"error: {e}")
if __name__=="__main__":main()
