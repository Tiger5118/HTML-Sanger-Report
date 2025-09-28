#!/usr/bin/env python3
import os
import glob
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
import subprocess
from html import escape

# --- CONFIGURATION ---
ab1_directory = "./My_Sequencing_Results_Group_01_Wolbachhia_trypanosom_20250926_2025-09-26-15-28-00"
raw_fasta_dir = "./raw_fasta"
align_dir = "./alignments"
consensus_dir = "./consensus"
html_dir = "./html_reports"
muscle_exe = "/opt/anaconda3/bin/muscle"

# Define genes
genes = ["Tryp", "wAlbB", "WSP"]
quality_cutoff = 30
window_size = 10

# --- CREATE OUTPUT FOLDERS PER GENE ---
for main_folder in [raw_fasta_dir, align_dir, consensus_dir, html_dir]:
    for gene in genes + ["Unknown"]:
        os.makedirs(os.path.join(main_folder, gene), exist_ok=True)

# --- HELPER FUNCTIONS ---
def read_ab1_with_quality_and_traces(file_path):
    rec = SeqIO.read(file_path, "abi")
    seq = rec.seq
    if "phd_quality" in rec.annotations:
        qual = rec.annotations["phd_quality"]
    elif "abif_raw" in rec.annotations and "PCON2" in rec.annotations["abif_raw"]:
        qual = rec.annotations["abif_raw"]["PCON2"]
    else:
        qual = [40] * len(seq)
    trace_data = {}
    if "abif_raw" in rec.annotations:
        abif = rec.annotations["abif_raw"]
        trace_data = {
            'A': abif.get('DATA9', []),
            'C': abif.get('DATA10', []),
            'G': abif.get('DATA11', []),
            'T': abif.get('DATA12', []),
            'peak_locations': abif.get('PLOC2', []),
            'called_bases': abif.get('PBAS2', [])
        }
        if not trace_data['A']:
            trace_data = {
                'A': abif.get('DATA1', []),
                'C': abif.get('DATA2', []),
                'G': abif.get('DATA3', []),
                'T': abif.get('DATA4', []),
                'peak_locations': abif.get('PLOC1', []),
                'called_bases': abif.get('PBAS1', [])
            }
    return seq, qual, trace_data

def trim_low_quality(seq, qual, cutoff=30, window=10):
    start, end = 0, len(seq)
    for i in range(len(seq) - window + 1):
        if sum(qual[i:i+window]) / window >= cutoff:
            start = i
            break
    for i in range(len(seq) - window, -1, -1):
        if sum(qual[i:i+window]) / window >= cutoff:
            end = i + window
            break
    return seq[start:end], qual[start:end], start, len(seq) - end

def reverse_complement(seq):
    return str(Seq(seq).reverse_complement())

def create_chromatograph_svg(trace_data, seq, qual, left_trim, right_trim, point_width=5, height=450):
    if not trace_data:
        return "<p>Chromatograph data not available for this file.</p>"
    peak_locations = trace_data.get('peak_locations', [])
    traces = {base: trace_data.get(base, []) for base in ['A','C','G','T']}
    trace_lengths = [len(traces[b]) for b in traces if traces[b]]
    if not trace_lengths:
        return "<p>No trace data available.</p>"
    full_trace_length = max(trace_lengths)
    width = full_trace_length * point_width
    max_val = max(max(traces[b]) for b in traces if traces[b])
    y_scale = (height - 80) / max_val
    colors = {'A':'#00AA00','C':'#0066FF','G':'#333333','T':'#FF3333'}
    svg_content = f'<svg width="{width}" height="{height}" xmlns="http://www.w3.org/2000/svg">\n'
    svg_content += f'<rect width="{width}" height="{height}" fill="white" stroke="#ccc" stroke-width="1"/>\n'
    if peak_locations and len(seq) > 0:
        seq_len = min(len(seq), len(peak_locations))
        if left_trim > 0:
            left_trim_x = (peak_locations[left_trim] / full_trace_length) * width if left_trim < len(peak_locations) else 0
            svg_content += f'<rect x="0" y="0" width="{left_trim_x}" height="{height}" fill="rgba(255,100,100,0.25)"/>\n'
        if right_trim > 0:
            right_trim_start = seq_len - right_trim
            if right_trim_start < len(peak_locations):
                right_trim_x = (peak_locations[right_trim_start] / full_trace_length) * width
                svg_content += f'<rect x="{right_trim_x}" y="0" width="{width-right_trim_x}" height="{height}" fill="rgba(255,100,100,0.25)"/>\n'
    for base in ['A','C','G','T']:
        if not traces[base]:
            continue
        path_data = f'M 0 {height-60-(traces[base][0]*y_scale)}'
        for i in range(1, len(traces[base])):
            x = i * point_width
            y = height-60-(traces[base][i]*y_scale)
            y = max(0,min(y,height-60))
            path_data += f' L {x} {y}'
        svg_content += f'<path d="{path_data}" stroke="{colors[base]}" stroke-width="1.5" fill="none" opacity="0.85"/>\n'
    if peak_locations and len(seq) > 0:
        seq_len = min(len(seq), len(peak_locations))
        for i in range(seq_len):
            if i >= len(peak_locations):
                continue
            peak_pos = peak_locations[i]
            x = peak_pos * point_width
            base = str(seq[i]) if i < len(seq) else 'N'
            quality = qual[i] if i < len(qual) else 0
            text_color = "#000" if quality>=30 else "#ff6600" if quality>=20 else "#cc0000"
            svg_content += f'<text x="{x}" y="{height-45}" font-family="monospace" font-size="12" fill="{text_color}" text-anchor="middle">{base}</text>\n'
    svg_content += '</svg>'
    return f'<div style="overflow-x:auto; border:1px solid #ccc; padding:5px;">{svg_content}</div>'

def generate_html_report(sample, original_reads_data, trimmed_records, aln_records, consensus_seq, html_file, combined_alignment_records=None):
    css_style = """
    <style>
        body { font-family: Arial, sans-serif; margin:20px; background:#fafafa; }
        .chromatograph { border:2px solid #ddd; margin:30px 0; padding:15px; background:#fff; border-radius:8px; }
        .seq-block { font-family:monospace; white-space:pre-wrap; line-height:1.5; border:1px solid #ccc; padding:15px; margin-bottom:20px; background:#f8f8f8; border-radius:4px; overflow-x:auto; }
        .base-good { color:black; font-weight:bold; }
        .base-medium { color:orange; }
        .base-poor { color:red; }
        .base-trimmed { background-color:#ffcccc; color:#666; }
        .base-rc { background-color:#ccffcc; }
        .base-rc-trimmed { background-color:#ff9999; color:#666; }
        h1 { color:#333; border-bottom:3px solid #4CAF50; padding-bottom:10px; }
        h2 { color:#555; border-bottom:1px solid #ddd; padding-bottom:5px; }
        h3 { color:#666; margin-top:20px; }
    </style>
    """
    with open(html_file,"w") as f:
        f.write(f"<html><head><title>{sample}</title>{css_style}</head><body>\n")
        f.write(f"<h1>Sequencing Report: {escape(sample)}</h1>\n")

        # Chromatograms
        for rec_id,data in original_reads_data.items():
            f.write(f'<div class="chromatograph"><h3>{escape(rec_id)}</h3>')
            f.write(create_chromatograph_svg(data['trace_data'], data['full_seq'], data['full_qual'], data['left_trim'], data['right_trim']))
            f.write('</div>')

        # Trimmed sequences
        f.write('<h2>Trimmed Sequences</h2><div class="seq-block">')
        for rec_id,data in original_reads_data.items():
            seq_html=""
            for i,b in enumerate(data['full_seq']):
                q = data['full_qual'][i] if i<len(data['full_qual']) else 0
                cls = 'base-good' if q>=30 else 'base-medium' if q>=20 else 'base-poor'
                if i<data['left_trim'] or i>=len(data['full_seq'])-data['right_trim']:
                    cls='base-trimmed' if not data['is_rc'] else 'base-rc-trimmed'
                elif data['is_rc']:
                    cls+=' base-rc'
                seq_html+=f"<span class='{cls}'>{escape(b)}</span>"
            f.write(f"<h3>{escape(rec_id)}</h3>{seq_html}<br>")
        f.write('</div>')

        # Alignment
        if aln_records:
            f.write('<h2>Multiple Sequence Alignment</h2><div class="seq-block"><pre>')
            max_id_len = max(len(rec.id) for rec in aln_records)
            for rec in aln_records:
                f.write(f"{rec.id.ljust(max_id_len)}  {str(rec.seq)}\n")
            f.write('</pre></div>')

        # Consensus
        if consensus_seq:
            f.write('<h2>Consensus Sequence</h2><div class="seq-block"><pre>')
            f.write(escape(consensus_seq))
            f.write('</pre></div>')

        # Combined alignment (all samples of gene)
        if combined_alignment_records:
            f.write('<h2>Combined Alignment of All Samples (Gene)</h2><div class="seq-block"><pre>')
            max_id_len = max(len(rec.id) for rec in combined_alignment_records)
            for rec in combined_alignment_records:
                f.write(f"{rec.id.ljust(max_id_len)}  {str(rec.seq)}\n")
            f.write('</pre></div>')

        f.write('</body></html>')

# --- MAIN PROCESSING ---
ab1_files = glob.glob(os.path.join(ab1_directory,"*.ab1"))
samples = sorted(list({os.path.basename(f).split("_F_")[0].split("_R_")[0] for f in ab1_files}))
print("Detected samples:", samples)

# Store all alignments per gene and consensus
gene_alignments = {g:[] for g in genes+["Unknown"]}
gene_consensus_records = {g:[] for g in genes+["Unknown"]}

for s in samples:
    print(f"\n🚀 Processing sample: {s}")
    fwd_files = glob.glob(os.path.join(ab1_directory, f"{s}_F_*.ab1"))
    rev_files = glob.glob(os.path.join(ab1_directory, f"{s}_R_*.ab1"))
    if not fwd_files and not rev_files:
        print(f"⚠️ No reads found for sample {s}, skipping.")
        continue

    gene = next((g for g in genes if g in s), "Unknown")
    raw_fasta_gene_dir = os.path.join(raw_fasta_dir, gene)
    align_gene_dir = os.path.join(align_dir, gene)
    consensus_gene_dir = os.path.join(consensus_dir, gene)
    html_gene_dir = os.path.join(html_dir, gene)

    trimmed_seq_records = []
    qual_records = {}
    original_reads_data = {}

    # --- Process reads (forward/reverse) ---
    for f in fwd_files:
        full_seq, full_qual, trace_data = read_ab1_with_quality_and_traces(f)
        trimmed_seq, trimmed_qual, left_trim, right_trim = trim_low_quality(full_seq, full_qual, quality_cutoff, window_size)
        rec_id = os.path.basename(f)
        original_reads_data[rec_id] = {'full_seq':full_seq,'full_qual':full_qual,'left_trim':left_trim,'right_trim':right_trim,'is_rc':False,'trace_data':trace_data}
        trimmed_seq_records.append(SeqRecord(trimmed_seq,id=rec_id,description="Forward"))
        qual_records[rec_id] = trimmed_qual
    for r in rev_files:
        full_seq, full_qual, trace_data = read_ab1_with_quality_and_traces(r)
        trimmed_seq, trimmed_qual, left_trim, right_trim = trim_low_quality(full_seq, full_qual, quality_cutoff, window_size)
        rc_seq = reverse_complement(trimmed_seq)
        rec_id = os.path.basename(r)
        full_seq_rc = reverse_complement(full_seq)
        full_qual_rc = full_qual[::-1]
        trace_data_rc = {}
        if trace_data:
            trace_data_rc = {
                'A': trace_data.get('T',[])[::-1],
                'C': trace_data.get('G',[])[::-1],
                'G': trace_data.get('C',[])[::-1],
                'T': trace_data.get('A',[])[::-1],
                'peak_locations':[len(trace_data.get('A',[]))-pos-1 for pos in reversed(trace_data.get('peak_locations',[]))],
                'called_bases': trace_data.get('called_bases',[])[::-1]
            }
        original_reads_data[rec_id] = {'full_seq':full_seq_rc,'full_qual':full_qual_rc,'left_trim':right_trim,'right_trim':left_trim,'is_rc':True,'trace_data':trace_data_rc}
        trimmed_seq_records.append(SeqRecord(rc_seq,id=rec_id,description="Reverse complement"))
        qual_records[rec_id] = trimmed_qual[::-1]

    # --- Write trimmed FASTA ---
    raw_fasta_file = os.path.join(raw_fasta_gene_dir,f"{s}_raw.fasta")
    SeqIO.write(trimmed_seq_records,raw_fasta_file,"fasta")

    # --- Align with MUSCLE ---
    aln_file = os.path.join(align_gene_dir,f"{s}_aln.fasta")
    subprocess.run([muscle_exe,"-align",raw_fasta_file,"-output",aln_file],check=True)
    aln_records = list(SeqIO.parse(aln_file,"fasta"))
    gene_alignments[gene].extend(aln_records)

    # --- Consensus per sample ---
    aln_length = len(aln_records[0].seq) if aln_records else 0
    consensus_seq=""
    for i in range(aln_length):
        column_bases=[]
        for rec in aln_records:
            base = rec.seq[i]
            if base=="-": continue
            q = qual_records.get(rec.id,[40]*len(rec.seq))
            gap_count = str(rec.seq[:i]).count('-')
            idx = i-gap_count
            quality = q[idx] if 0<=idx<len(q) else 0
            column_bases.append((base,quality))
        consensus_seq+=max(column_bases,key=lambda x:x[1])[0] if column_bases else "-"
    consensus_file = os.path.join(consensus_gene_dir,f"{s}_consensus.fasta")
    SeqIO.write([SeqRecord(Seq(consensus_seq),id=s,description="Consensus")],consensus_file,"fasta")
    gene_consensus_records[gene].append(SeqRecord(Seq(consensus_seq),id=s,description="Consensus"))

    # --- HTML report per sample ---
    html_file = os.path.join(html_gene_dir,f"{s}_report.html")
    generate_html_report(s,original_reads_data,trimmed_seq_records,aln_records,consensus_seq,html_file)
    print(f"✅ Sample processed: {s}")

# --- Align all consensus sequences per gene ---
for gene, consensus_list in gene_consensus_records.items():
    if not consensus_list:
        continue
    temp_consensus_file = os.path.join(align_dir, gene, f"{gene}_consensus_temp.fasta")
    SeqIO.write(consensus_list, temp_consensus_file, "fasta")

    aligned_consensus_file = os.path.join(align_dir, gene, f"{gene}_consensus_alignment.fasta")
    subprocess.run([muscle_exe, "-align", temp_consensus_file, "-output", aligned_consensus_file], check=True)

    combined_consensus_records = list(SeqIO.parse(aligned_consensus_file, "fasta"))
    gene_consensus_records[gene] = combined_consensus_records
    print(f"✅ Consensus sequences aligned for {gene}: {aligned_consensus_file}")

# --- Combined HTML reports with aligned consensus ---
for gene, recs in gene_consensus_records.items():
    html_gene_dir = os.path.join(html_dir, gene)
    combined_file = os.path.join(html_gene_dir, f"{gene}_combined_report.html")
    report_files = sorted([os.path.join(html_gene_dir,f) for f in os.listdir(html_gene_dir) 
                           if f.endswith(".html") and not f.endswith("_combined_report.html")])
    if not report_files:
        continue

    with open(combined_file, "w") as out:
        out.write(f"<html><head><title>Combined Reports {gene}</title></head><body>\n<h1>Combined Sanger Reports: {gene}</h1>\n<div class='toc'><h2>Table of Contents</h2>\n")
        for rf in report_files:
            sample_name = os.path.basename(rf).replace("_report.html", "")
            out.write(f'<a href="#{sample_name}">{sample_name}</a>\n')
        out.write("</div>\n")

        # Append each individual sample report
        for rf in report_files:
            sample_name = os.path.basename(rf).replace("_report.html", "")
            out.write(f'<section id="{sample_name}">\n<h2>{sample_name}</h2>\n')
            with open(rf, "r") as f:
                content = f.read()
                for tag in ["<html>", "</html>", "<head>", "</head>", "<body>", "</body>"]:
                    content = content.replace(tag, "")
            out.write(content)
            out.write("</section>\n")

        # Append aligned consensus sequences per gene
        if recs:
            out.write('<h2>Aligned Consensus Sequences of All Samples (Gene)</h2><div class="seq-block"><pre>')
            max_id_len = max(len(rec.id) for rec in recs)
            for rec in recs:
                out.write(f"{rec.id.ljust(max_id_len)}  {str(rec.seq)}\n")
            out.write('</pre></div>')

        out.write("</body></html>")
    print(f"✅ Combined HTML report with aligned consensus created: {combined_file}")

print("\n🎉 All samples, alignments, consensus, and combined reports processed successfully!")
