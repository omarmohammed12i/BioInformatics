"""Optional Tkinter visualizer backed by the BioKit core algorithms."""
import tkinter as tk
from tkinter import ttk,messagebox
from . import lab1_dna as l1,lab2_ops as l2,lab5_motif_score as l5,lab7_rearrangements as l7

class BioKitGUI:
    def __init__(self,root):
        self.root=root;root.title("BioKit Visualizer");root.geometry("900x640")
        bar=ttk.Frame(root,padding=8);bar.pack(fill="x")
        ttk.Label(bar,text="DNA sequence").pack(side="left");self.seq=tk.StringVar(value="ATGCGTTAGCGGCCATTGAATTCAAGCTTGGGGCCCGATATATTAGCGCGCGCGAATT")
        ttk.Entry(bar,textvariable=self.seq,width=55).pack(side="left",padx=6)
        ttk.Label(bar,text="Enzyme").pack(side="left");self.enzyme=tk.StringVar(value="GAATTC");ttk.Entry(bar,textvariable=self.enzyme,width=10).pack(side="left")
        ttk.Button(bar,text="Refresh",command=self.refresh).pack(side="left",padx=6)
        self.tabs=ttk.Notebook(root);self.tabs.pack(fill="both",expand=True)
        self.canvases={}
        for title in ("Restriction map","GC windows","Motif logo","Permutation"):
            frame=ttk.Frame(self.tabs);self.tabs.add(frame,text=title);c=tk.Canvas(frame,bg="white",highlightthickness=0);c.pack(fill="both",expand=True);self.canvases[title]=c
        self.refresh()
    def refresh(self):
        try:
            seq=self.seq.get().upper();enzyme=self.enzyme.get().upper();l1.gc_content(seq);l1.gc_content(enzyme)
            sites=l1.find_sites(seq,enzyme);digest=l2.digest(seq,enzyme,1)
        except (ValueError,TypeError) as e:messagebox.showerror("BioKit input error",str(e));return
        c=self.canvases["Restriction map"];c.delete("all");w=max(c.winfo_width(),700);x0=50;x1=w-50;y=120;c.create_line(x0,y,x1,y,width=5,fill="#54758f");c.create_text(x0,y-25,text="0");c.create_text(x1,y-25,text=str(len(seq)))
        for p in sites:
            x=x0+(p-1)/max(1,len(seq))*(x1-x0);c.create_line(x,y-15,x,y+15,fill="#c33",width=2);c.create_text(x,y+32,text=str(p))
        c.create_text(w/2,200,text="fragment lengths: "+str([len(x) for x in digest]))
        c=self.canvases["GC windows"];c.delete("all");step=max(1,min(20,len(seq)))
        if seq:
            vals=[l1.gc_content(seq[i:i+step]) for i in range(max(1,len(seq)-step+1))];cw=max(c.winfo_width(),700);ch=max(c.winfo_height(),400);c.create_line(45,ch-40,cw-20,ch-40);c.create_line(45,20,45,ch-40)
            points=[]
            for i,v in enumerate(vals):points.extend((45+i*(cw-70)/max(1,len(vals)-1),ch-40-v*(ch-80)))
            if len(points)>=4:c.create_line(*points,fill="#287a4b",width=2)
            c.create_text(cw/2,15,text=f"GC fraction in sliding windows (window={step})")
        c=self.canvases["Motif logo"];c.delete("all")
        if len(seq)>=4:
            motifs=[seq[i:i+4] for i in range(0,min(len(seq)-3,16),4)];p=l5.profile(motifs);colors={"A":"#2c9c5b","C":"#3478c8","G":"#e6a321","T":"#d14c4c"};x=70
            for i in range(4):
                y=330
                for b in "ACGT":
                    n=p[b][i]
                    if n:c.create_text(x,y,text=b,font=("Arial",12+6*n,"bold"),fill=colors[b]);y-=min(50,12*n)
                x+=130
            c.create_text(350,25,text="Motif logo from shared Lab 5 profile counts")
        c=self.canvases["Permutation"];c.delete("all");perm=(6,1,2,3,4,5) if len(seq)>0 else (1,)
        trace=l7.simple_reversal_sort(perm);levels=[perm]+[step[1] for step in trace];cw=max(c.winfo_width(),700)
        for row,p in enumerate(levels):
            y=45+row*55
            for j,v in enumerate(p):
                x=70+j*min(95,(cw-130)/max(1,len(p)));c.create_oval(x,y,x+35,y+35,fill="#dceaf2",outline="#54758f");c.create_text(x+17,y+17,text=str(v))
        c.create_text(cw/2,20,text="Simple reversal-sort trace from shared Lab 7 function")
def main():
    root=tk.Tk();BioKitGUI(root);root.mainloop()
if __name__=="__main__":main()
