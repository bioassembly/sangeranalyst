<h1 align="center"><img src="public/assets/favicon.ico" width="32" height="32" /> SangerAnalyst — A Free, Web-Based Sanger Sequencing Analysis Tool</h1>

<p align="center">
  <img src="https://img.shields.io/badge/100%25-Free-FFD60A?style=for-the-badge" />
</p>

---

SangerAnalyst provides a lightning-fast and straightforward way to process Sanger chromatograms within seconds—no installation required and 100% free.

The application performs automated quality trimming, forward–reverse read alignment, consensus generation guided by per-base Phred scores, and anchor-based primer trimming. It also produces a clear conflict report, making mismatches, gaps, and low-confidence positions immediately visible.

This streamlined workflow enables users to obtain an accurate consensus sequence while saving significant time and avoiding the usual manual analysis headaches.

SangerAnalyst is available as a **browser tool**. Its analysis API is private; local installation and direct API use are not offered.

👉 **Support new features on the web:**  
https://bioassembly.github.io/sangeranalyst

---

## ✨ Features

- **Input chromatograms** — forward/reverse traces appear immediately on file selection or **Try demo data**, with zoom, pan, quality shading and secondary-peak markers. Typical-peak scaling keeps neighboring peaks readable; **Fit all peaks** reveals full heights. Select a marker or choose a peak to inspect its bases and original-signal ratio. Traces work without the analysis API. Secondary-peak markers appear after Analyze and refilter locally when trimming or threshold settings change.
- **Single-read analysis.** Turn on **Single chromatogram**. The read tabs show primary calls and add **With ambiguity codes** when a secondary peak changes a FASTA base. Click a highlighted base to inspect it in the chromatogram. **Primer trimmed read** uses the same display for the bases kept by primers.
- **Manual read ranges.** Open **Manual trimming** above the chromatograms and slide either blue edge to adjust the kept bases. Drag elsewhere on a trace to pan. **Reset Trimming Regions** restores Mott trimming.
- **Consensus edits.** Open **Edit consensus bases** below a consensus FASTA. Choose a position and replacement base, or restore the automatic call. Copy, download, and BLAST use the edited FASTA. The analysis report lists the changes alongside the original evidence.
- **Final read alignment** — consensus tabs bring together the final FASTA, alignment, and exports, with mismatch, gap, mixed-base, and `N` highlighting. Select a conflict to inspect the corresponding chromatogram bases.
- **Read-coverage maps** — forward and reverse reads share a full-merge coordinate axis. Red boundaries show the region used for consensus, while shading marks excluded regions. Coloured markers identify mismatches, mixed bases, and `NNNN`; white gaps appear only on the affected read.
- **Primer-binding visualization** — below the primer-trimmed FASTA, the map shows primer sites, gaps, mismatches, and the retained span. Single-read maps use the original chromatogram positions. Paired maps use Full Merge positions.
- **Quality-weighted consensus** — Mott trimming, automatic orientation detection, statistically validated overlap, PolyPhred-style heterozygote calling (IUPAC codes), and conflict/secondary-peak reports embedded in each output.
- **Smart upload & primer handling** — drag & drop `.ab1` auto-pairing (`_F`/`_R`, `27F`/`1492R`, etc.), 1-click `⇄` F/R swap, plus FASTA (`.fasta`/`.fa`/`.fna`/`.txt`) or pasted primer sequences (IUPAC accepted, min 10 bases).
- **Clean FASTA & Full Report exports** — High-Confidence Consensus, Full Merge, and conditional Primer-Trimmed Consensus each provide **Copy FASTA** / **Download `.fasta`** (strict FASTA for BLAST/SnapGene/Biopython) alongside **Copy Report** / **Download Report (`.txt`)**; IUPAC ambiguity bases are highlighted strictly on sequence lines.
- **Demo dataset** — **Try demo data** button loads the bundled control files instantly.
- **Remembered settings** — Mott cutoff, min Phred, and secondary-peak threshold persist in your browser (localStorage).
- **Mobile-friendly** — responsive layout, FAQ accordion, tooltips, and inline validation (5 MB per `.ab1`, ABIF signature check).

---

## 📂 Demo Dataset

A publicly available control dataset is provided for users to test the tool without uploading their own files.

### **Source**
CRISPR-Cas9 edited cane toad *tyrosinase* gene — control samples (public domain data)  
DOI: https://doi.org/10.1101/2025.05.15.654396

### **Included demo files**
- `fwd_control.ab1`  
- `rev_control.ab1`  
- `primer_fwd.fasta`  
- `primer_rev.fasta`  

These files are available in the **`public/demo/`** directory of this repository (also loadable directly in the app via the **Try demo data** button).

---

## 🚀 Usage Guide

### **1. Open the Webpage**  
Visit **https://bioassembly.github.io/sangeranalyst**

### **2. Upload Input Files**
For a consensus, choose the forward and reverse `.ab1` files. Turn on **Single chromatogram** to show one **Chromatogram (.ab1)** field. Optional primers work in either mode. Switching modes keeps the files you chose in each mode and the primers you entered.

### **3. Adjust Processing Settings (Optional)**  
Defaults work well for most datasets (Mott `0.1`, min Phred `20`, secondary peak `33%`).  
- **Mott Trim Cutoff** — Controls how aggressively low-quality regions are removed before alignment.  
- **Minimum Base Phred Quality** — Controls which calls support the consensus. The read FASTAs also show bases below this cutoff as **`N`**.
- **Secondary peak threshold (%)** — Sets the minimum secondary-to-primary peak height ratio for reporting a peak.

  <img src="public/assets/secondary_peak-min.png" width="96" height="96"/>
### **4. Run `Analyze`**  
Click **Analyze** to generate the FASTAs and reports. The server clears the temporary workspace after each run. Low-confidence paired runs can be kept in a limited archive.

### **5. Inspect Results**
Switch between result tabs to review the FASTAs and reports. With a pair, the consensus tabs also show coverage maps and alignments. Highlighted consensus conflicts take you to the corresponding chromatogram bases.

Single-read analysis opens the **Single read** tab and adds **Primer trimmed read** when at least one primer supports a cut. Paired analysis opens **High confidence**, **Full merge**, **Forward read**, and **Reverse read**, plus **Primer trimmed** when available.

#### 🔹 High-Confidence Consensus  
Derived from the region that passes the forward–reverse overlap check. The alignment shows conflicts and gaps, and lets you inspect both reads at a disagreement. A mixed base supported by a secondary peak can appear as an IUPAC code.

#### 🔹 Full Merge  
A full-span merge of both chromatogram alignments. This is where longer amplicons shine: on a ~1,500 bp template, ~900 bp forward and reverse reads share only ~300 bp of overlap — the Full Merge reconstructs the entire 1,500 bp span, while bases outside the overlap originate from a single read (keep that caveat in mind for conclusions). For short amplicons it is mainly useful for mapping and reference visualization.

#### 🔹 Primer-Trimmed Consensus  
Primer regions removed from the full merge:  
`---Primer_F | -----High Confidence Consensus----- | Primer_R---`  
The binding map shows where each primer aligns on the full merge. Gapped primer alignments show the match in detail, and the read alignment below shows only the sequence retained after trimming. Regions outside the validated overlap still rely on a single read; primer trimming does not make them high confidence.

---

## 🔍 Reviewing and Exporting Results

The consensus tabs keep each sequence, alignment, and export buttons together. The coverage maps show the full assembly and the region used for the selected consensus.

After **Analyze**, each read tab has two FASTAs in the original read orientation. Both use Mott trimming and mask calls below the minimum Phred score with `N`. **Primary calls** keeps the remaining sequencer calls. **Mixed bases (IUPAC)** adds qualifying secondary peaks to those calls. Each FASTA can be copied or downloaded separately. The **Primer trimmed read** tab shows the binding map and alignment below the two FASTAs.

The shared **Secondary-peak detection** table follows the selected tab's sequence positions. Use a peak marker or the peak picker to inspect the original `.ab1` signal. Peak screening runs on the server during **Analyze**. Changing the Mott cutoff or peak threshold filters the cached trace markers. Run **Analyze** again to update the FASTAs and reports.

Secondary peaks do not automatically produce mixed-base consensus calls. IUPAC ambiguity codes are used when both reads meet the quality threshold and disagree, and a secondary peak supports the same base pair. The demo can therefore show a secondary peak without an IUPAC ambiguity code in its consensus.

Click an `N` in the FASTA view to inspect its chromatogram positions when the read data supplies a trace link. Use **Copy FASTA** or **Download .fasta** for a clean sequence, or export the complete text report.

**NCBI BLASTn** and **NCBI BLASTx** open a new tab with the selected FASTA already filled in. BLASTn searches nucleotide databases. BLASTx translates the DNA and searches protein databases. Choose your search options and click **BLAST** on the NCBI page. Editing reads, primers, or settings disables these actions until you run **Analyze** again. [NCBI BLAST program guide](https://blast.ncbi.nlm.nih.gov/blast/BLAST_guide.pdf)

If the overlap check fails, Full Merge and Primer-Trimmed sequences are still available when the analysis can produce them. The maps show the consensus span and flag the failed overlap. Warnings and reports also identify identical uploads, sequences made entirely of `N`s, and results where most called bases have support from only one read. Keep the text report with any sequence you plan to review later.

Further interface proposals are recorded in the [improvement plan](docs/UI_IMPROVEMENT_PLAN.md).

---

## Citation

If you use SangerAnalyst in your work, cite the software using [CITATION.cff](CITATION.cff) or one of the formats below.

**APA 7**

> Bioassembly. (2026). *SangerAnalyst* (Version 1.3.0) [Computer software]. <https://bioassembly.github.io/sangeranalyst/>

**BibTeX**

```bibtex
@software{bioassembly_sangeranalyst,
  author = {{Bioassembly}},
  title = {{SangerAnalyst}},
  year = {2026},
  version = {1.3.0},
  url = {https://bioassembly.github.io/sangeranalyst/}
}
```

---

## Version history

The earlier milestones are based on the commit history. The `v1.3.0` tag identifies the version cited above.

| Version | Frontend revision | Milestone |
| --- | --- | --- |
| `0.x` | `3c2f7fb` | Original browser tool before the move to Astro. |
| `1.0.0` | `b6a9ec9` | Astro frontend and bundled demo loader. |
| `1.1.0` | `c74f0a1` | Interactive chromatograms, peak inspection, and coverage maps. |
| `1.2.0` | `61524c3` | Assembly evidence, links to original trace bases, prefilled BLAST, and single-site primer matching. |
| `1.3.0` | `v1.3.0` | Single-read analysis, individual read FASTAs, and primer binding maps for single reads. |

---

## 🛠️ Roadmap (To-Do Next)

- 🧭 **Reference mapping** — align consensus to a reference and highlight differences.  
- 📦 **Batch processing** — analyze multiple samples at once.
- 📈 **Viewer enhancements** — consistent orientation and quality preview across analysis routes.

---

## 📚 Acknowledgement

This project uses **BioPython** for AB1 parsing and core sequence utilities. Its modules provide reliable foundational functions required for Sanger data processing.

---

<p align="center">
  <sub>Made for easy, fast, and accurate Sanger sequencing analysis.</sub>
</p>
