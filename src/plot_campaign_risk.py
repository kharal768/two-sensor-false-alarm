"""Build the LaTeX source for Figure 1 from the exact evaluated risks.

Read the matched comparison grid and write risk_curve.tex and figure_1.tex.
"""
from fractions import Fraction as F
import json

from result_paths import results_directory

ROOT = results_directory()


def picture(rows):
    def line(x,y,u,v):
        return rf'\qbezier({x:.3f},{y:.3f})({(x+u)/2:.3f},{(y+v)/2:.3f})({u:.3f},{v:.3f})'
    commands=[r'\setlength{\unitlength}{1.18pt}',r'\begin{picture}(344,123)',r'\thinlines']
    x0,y0=38,23
    dx,dy=282,87
    for p in (0,0.5,1,1.5):
        y=y0+p*dy/1.7
        commands.extend([r'{\color{black!18}'+line(x0,y,x0+dx,y)+'}',rf'\put(15,{y-2:.3f}){{\makebox(19,0)[r]{{\small {p:g}}}}}'])
    commands.extend((line(x0,y0,x0+dx,y0),line(x0,y0,x0,y0+dy)))
    for rate in (0,.03,.06,.09,.12,.15):
        x=x0+rate*dx/.15
        commands.append(rf'\put({x:.3f},15){{\makebox(0,0){{\small {rate:.2f}}}}}')
    y=y0+.5*dy/1.7
    for x in range(38,319,8):commands.append(r'{\color{black!65}'+line(x,y,min(x+4,x0+dx),y)+'}')
    for k,color in [('nominal','blue!65!black'),('ab','red!65!black')]:
        xy=[(x0+float(F(r['rate']))*dx/.15,y0+100*float(F(r[k]))*dy/1.7) for r in rows]
        width = '0.55pt' if k == 'nominal' else '1.15pt'
        commands.append(r'{\color{'+color+r'}\linethickness{'+width+'}')
        commands.extend(line(*a,*b) for a,b in zip(xy,xy[1:]))
        commands.append('}')
    witness=next(r for r in rows if F(r['rate'])==F(3,100))
    x=x0+dx/5;y=y0+100*float(F(witness['nominal']))*dy/1.7
    commands.extend([rf'\put({x:.3f},{y:.3f}){{\circle*{{3.2}}}}',rf'\put({x+10:.3f},{y+2:.3f}){{\small $r=0.03$ witness}}',r'\put(180,4){\makebox(0,0){\small Switch probability per transition ($r$)}}',r'\put(38,115){\small False-alarm probability (\%)}',r'{\color{blue!65!black}\linethickness{0.55pt}'+line(215,93,237,93)+'}',r'\put(244,93){\small Nominal ABC ($h=11$)}',r'{\color{red!65!black}\linethickness{1.15pt}'+line(215,81,237,81)+'}',r'\put(244,81){\small AB ($h=13$)}',r'\put(244,69){\small 0.5\% cap (dashed)}',r'\end{picture}'])
    return '%\n'.join(commands)


if __name__=='__main__':
    data=json.loads((ROOT/'matched_comparison.json').read_text(encoding='utf-8'))
    (ROOT/'risk_curve.tex').write_text(picture(data['curves'])+'\n',encoding='utf-8')
    (ROOT / 'figure_1.tex').write_text('\\documentclass[11pt]{article}\n\\usepackage[T1]{fontenc}\n\\usepackage{lmodern,xcolor}\n\\usepackage[paperwidth=418pt,paperheight=158pt,margin=6pt,noheadfoot]{geometry}\n\\pagestyle{empty}\n\\begin{document}\n\\noindent\\input{risk_curve.tex}\\par\n\\end{document}\n', encoding='utf-8')
