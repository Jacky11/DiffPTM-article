# Figure S9: organisation of DiffPTM (hand-drawn SVG; edit freely in Inkscape/Illustrator)
W, H = 1000, 460
blue, orange, green, ink, grey = "#2a78d6", "#eb6834", "#1baf7a", "#222", "#777"
def box(x, y, w, h, title, lines, col):
    s = f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="10" fill="white" stroke="{col}" stroke-width="2.5"/>'
    s += f'<text x="{x+w/2}" y="{y+24}" text-anchor="middle" font-weight="bold" font-size="15" fill="{col}">{title}</text>'
    for i, l in enumerate(lines):
        s += f'<text x="{x+w/2}" y="{y+48+i*18}" text-anchor="middle" font-size="12.5" fill="{ink}">{l}</text>'
    return s
def arrow(x1, y1, x2, y2):
    return f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{grey}" stroke-width="2" marker-end="url(#a)"/>'
svg = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" font-family="Helvetica, Arial, sans-serif">',
       '<defs><marker id="a" markerWidth="10" markerHeight="10" refX="9" refY="5" orient="auto"><path d="M0,0 L10,5 L0,10 z" fill="#777"/></marker></defs>',
       f'<rect width="{W}" height="{H}" fill="white"/>']
# inputs
svg.append(box(20, 40, 170, 120, "PTM assay", ["sites x samples", "MaxQuant, Spectronaut, PD,", "FragPipe, DIA-NN", "localisation, flags"], ink))
svg.append(box(20, 190, 170, 120, "Proteome assay", ["proteins x samples", "same or different samples", "annotation: condition,", "factor, subject"], ink))
svg.append(box(20, 340, 170, 90, "Matching", ["identifier or", "peptide sequence (FASTA)", "shared parents averaged"], ink))
# data model
svg.append(box(230, 150, 190, 150, "One data model", ["log2 intensities", "detection pattern kept", "normalisation, optional", "imputation", "site collapsing,", "contrasts"], ink))
svg.append(arrow(190, 100, 230, 190)); svg.append(arrow(190, 250, 230, 230)); svg.append(arrow(190, 385, 230, 270))
# strategies
svg.append(box(470, 30, 230, 120, "Single model (DiffPTM)", ["stack site + protein rows", "component x condition", "+ sample block", "test the interaction (limma)"], blue))
svg.append(box(470, 170, 230, 120, "Model then correct", ["fit site and protein", "separately, subtract;", "SEs combined (Satterthwaite)", "MSstatsPTM"], orange))
svg.append(box(470, 310, 230, 120, "Correct then model", ["site minus protein", "within each sample,", "robust regression + eBayes", "msqrob2PTM"], green))
for y in (90, 230, 370): svg.append(arrow(420, 225, 470, y))
# common output
svg.append(box(750, 130, 230, 190, "One result schema", ["feature, analysis, contrast,", "log2FC, SE, p, FDR, method", "", "DPA: site abundance", "DPU: site corrected for protein", "concordance, consensus calls,", "detection discordance"], ink))
for y in (90, 230, 370): svg.append(arrow(700, y, 750, 225))
svg.append(f'<text x="865" y="350" text-anchor="middle" font-size="12.5" fill="{grey}">reports: Excel + Methods paragraph,</text>')
svg.append(f'<text x="865" y="368" text-anchor="middle" font-size="12.5" fill="{grey}">editable PowerPoint, PDF, session</text>')
svg.append('</svg>')
open("figures/FigS9_workflow.svg", "w").write("\n".join(svg))
