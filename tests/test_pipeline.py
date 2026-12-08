import sys,tempfile,unittest,io,os
from pathlib import Path
from contextlib import redirect_stdout
from unittest.mock import patch
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from biotoolkit.pipeline import run_pipeline
from biotoolkit.cli import main as cli_main
from biotoolkit.repl import evaluate,main as repl_main

ROOT=Path(__file__).resolve().parents[1]
class PipelineTests(unittest.TestCase):
    def test_deterministic_six_sections_and_cli_parity(self):
        text=(ROOT/"data/example.fasta").read_text(encoding="utf-8")
        expected=run_pipeline(text,"GAATTC",input_label="example.fasta")
        self.assertEqual(run_pipeline(text,"GAATTC",input_label="example.fasta"),expected)
        self.assertIn("[1] FASTA summary\n",expected);self.assertIn("[6] Rearrangement demo\n",expected)
        repl_report=evaluate('run_pipeline('+repr(text)+', "GAATTC", 1, 4, 20, None, "example.fasta")',{})
        self.assertEqual(repl_report,expected)
        with tempfile.TemporaryDirectory() as td:
            input_path=Path(td)/"example.fasta";out=Path(td)/"report.txt";input_path.write_text(text,encoding="utf-8")
            capture=io.StringIO()
            with redirect_stdout(capture):status=cli_main(["pipeline","--fasta",str(input_path),"--enzyme","GAATTC","--output",str(out)])
            self.assertEqual(status,0);self.assertEqual(out.read_text(encoding="utf-8"),expected);self.assertEqual(capture.getvalue(),expected)
    def test_bad_input(self):
        with self.assertRaises(ValueError):run_pipeline(">x\nATGN", "GAATTC")
        with self.assertRaises(ValueError):run_pipeline(">x\nACGT", "GAATTC",input_label=r"C:\\private\\input.fasta")
    def test_fallback_and_safe_repl_parser(self):
        report=run_pipeline(">only\nACGTACGT", "GAATTC", input_label="only.fasta")
        self.assertIn("source: data/motif_example.txt (5 sequences)",report)
        with self.assertRaises(ValueError):evaluate("().__class__",{})
        with self.assertRaises(ValueError):evaluate("unknown_function(1)",{})
        output=io.StringIO()
        with patch("builtins.input",side_effect=["unknown","set x = 3","x","quit"]),redirect_stdout(output):repl_main()
        self.assertIn("error: unknown command 'unknown'. try 'help'.",output.getvalue())
        self.assertTrue(output.getvalue().rstrip().endswith("3"))
    def test_repl_pipeline_writes_shared_report(self):
        text=(ROOT/"data/example.fasta").read_text(encoding="utf-8")
        expected=run_pipeline(text,"GAATTC",input_label="example.fasta")
        with tempfile.TemporaryDirectory() as td:
            fasta=Path(td)/"example.fasta";fasta.write_text(text,encoding="utf-8")
            output=io.StringIO();cwd=os.getcwd()
            try:
                os.chdir(td)
                with patch("builtins.input",side_effect=[f'pipeline "{fasta}" GAATTC --motif-len 4 --window 20',"quit"]),redirect_stdout(output):repl_main()
                self.assertEqual(Path("report.txt").read_text(encoding="utf-8"),expected)
                self.assertIn(expected,output.getvalue())
            finally:os.chdir(cwd)
if __name__=="__main__":unittest.main()
