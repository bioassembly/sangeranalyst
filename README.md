<h1 align="center"><img src="public/assets/favicon.ico" width="32" height="32" /> SangerAnalyst — A Free, Web-Based Sanger Sequencing Analysis Tool</h1>

<p align="center">
  <img src="https://img.shields.io/badge/100%25-Free-FFD60A?style=for-the-badge" />
</p>

---

SangerAnalyst provides a lightning-fast and straightforward way to process Sanger chromatograms within seconds—no installation required and 100% free.

The application prepares a FASTA from one chromatogram or assembles a consensus from forward and reverse reads. Both modes use base quality and secondary-peak evidence and support optional primer trimming. The paired result shows mismatches, gaps, and low-confidence positions with links to the original traces where available.

This streamlined workflow enables users to obtain an accurate consensus sequence while saving significant time and avoiding the usual manual analysis headaches.

SangerAnalyst is available as a **browser tool**. Its analysis API is private; local installation and direct API use are not offered.

👉 **Support new features on the web:**  
https://bioassembly.github.io/sangeranalyst

[Latest release and changelog](https://github.com/bioassembly/sangeranalyst/releases/latest)

---

## ✨ Features

- **Input chromatograms** — forward/reverse traces appear immediately on file selection or **Try demo data**, with zoom, pan, quality shading and secondary-peak markers. Typical-peak scaling keeps neighboring peaks readable; **Fit all peaks** reveals full heights. Select a marker or choose a peak to inspect its bases and original-signal ratio. Traces work without the analysis API. Secondary-peak markers appear after Analyze and refilter locally when trimming or threshold settings change.
- **Single-read analysis.** Turn on **Single chromatogram**. The read tabs show primary calls and add **With ambiguity codes** when a secondary peak changes a FASTA base. Click a highlighted base to inspect it in the chromatogram. **Primer trimmed read** uses the same display for the bases kept by primers.
- **Manual read ranges.** Open **Manual trimming** above the chromatograms and slide either blue edge to adjust the kept bases. Drag elsewhere on a trace to pan. **Reset Trimming Regions** restores Mott trimming.
- **Consensus edits.** Open **Edit consensus bases** below a consensus FASTA. Choose a position and replacement base, or restore the automatic call. Copy, download, and BLAST use the edited FASTA. The analysis report lists the changes alongside the original evidence.
- **Final read alignment** — consensus tabs bring together the final FASTA, alignment, and exports, with mismatch, gap, mixed-base, and `N` highlighting. Select a conflict to inspect the corresponding chromatogram bases.
- **Read-coverage maps** — forward and reverse reads share a full-merge coordinate axis. Red boundaries show the region used for consensus, while shading marks excluded regions. Coloured markers identify mismatches, mixed bases, and `NNNN`; white gaps appear only on the affected read.
- **Primer-binding visualization** — below the primer-trimmed FASTA, the map shows primer sites, gaps, mismatches, and the retained span. Single-read maps use the original chromatogram positions. Paired maps use Full Merge positions.
- **Quality-weighted consensus.** Mott trimming, automatic read orientation, an overlap check, and mixed-base calls supported by both the reads and secondary-peak evidence.
- **Mixed bases confirmed by both reads.** When both reads show the same secondary peak, **With ambiguity codes** appears below the consensus as a second FASTA. Click a coded base to see both traces.
- **Smart upload & primer handling** — drag & drop `.ab1` auto-pairing (`_F`/`_R`, `27F`/`1492R`, etc.), 1-click `⇄` F/R swap, plus FASTA (`.fasta`/`.fa`/`.fna`/`.txt`) or pasted primer sequences (IUPAC accepted, min 10 bases).
- **Clean FASTA & Full Report exports** — High-Confidence Consensus, Full Merge, and conditional Primer-Trimmed Consensus each provide **Copy FASTA** / **Download `.fasta`** (strict FASTA for BLAST/SnapGene/Biopython) alongside **Copy Report** / **Download Report (`.txt`)**; IUPAC ambiguity bases are highlighted strictly on sequence lines.
- **Demo dataset** — **Try demo data** button loads the bundled control files instantly.
- **Remembered settings.** The browser saves the Mott cutoff, minimum Phred score, and secondary-peak threshold. **Reset to defaults** restores all three.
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
The default values are Mott `0.1`, minimum Phred `20`, and secondary peak `33%`. Use **Reset to defaults** in **Analysis settings** to restore them.
- **Mott Trim Cutoff** — Controls how aggressively low-quality regions are removed before alignment.  
- **Min Base Phred Quality.** Controls which calls support the consensus. The read FASTAs also show bases below this cutoff as `N`.
- **Secondary peak threshold (%)** — Sets the minimum secondary-to-primary peak height ratio for reporting a peak.

  <img src="public/assets/secondary_peak-min.png" width="96" height="96"/>
### **4. Run `Analyze`**  
Click **Analyze** to generate the FASTAs and reports. The server reads your chromatograms in memory and never saves them. It deletes its temporary results before it answers. The server log records settings, read quality, and errors, without sequences or file names.

### **5. Inspect Results**
Switch between result tabs to review the FASTAs and reports. With a pair, the consensus tabs also show coverage maps and alignments. Highlighted consensus conflicts take you to the corresponding chromatogram bases.

Single-read analysis opens the **Single read** tab and adds **Primer trimmed read** when at least one primer supports a cut. Paired analysis opens **High confidence**, **Full merge**, **Forward read**, and **Reverse read**, plus **Primer trimmed** when available.

#### 🔹 High-Confidence Consensus  
Derived from the region that passes the forward–reverse overlap check. The alignment shows conflicts and gaps, and lets you inspect both reads at a disagreement. A mixed base supported by a secondary peak can appear as an IUPAC code.

#### 🔹 Full Merge  
Full Merge covers the complete read alignment, including the bases at either end covered by one read. The map shows which read covers each part of the sequence.

#### 🔹 Primer-Trimmed Consensus  
The software selects one supported site per primer and favors the expected end when scores tie. The binding map and gapped alignments show the applied sites. If a primer cannot be anchored, its end falls back to the available boundary and the result explains why. Sequence outside the overlap can still rely on one read. When trimming would keep every base, use the FASTA in **Full merge** and review the primer result for the match details.

---

## 🔍 Reviewing and Exporting Results

The consensus tabs keep each sequence, alignment, and export buttons together. The coverage maps show the full assembly and the region used for the selected consensus.

Each read tab shows **Primary calls** in the original read orientation. It uses the Mott window or the manual range you selected and marks bases below the minimum Phred score as `N`. **With ambiguity codes** appears when qualifying secondary peaks change the FASTA. The legend explains each highlighted code on its own line. Click a highlighted base to see it in the chromatogram. **Primer trimmed read** shows its binding map below the FASTA.

The shared **Secondary-peak detection** section follows the selected tab's sequence positions. It distinguishes a completed screen with no detected peaks from partial coverage and unavailable screening. Use the peak picker or a peak marker to inspect the original `.ab1` signal. Changing trimming or the peak threshold updates the trace preview. Run **Analyze** again to update the FASTAs and reports.

Secondary peaks do not automatically produce mixed-base consensus calls. IUPAC ambiguity codes are used when both reads meet the quality threshold and disagree, and a secondary peak supports the same base pair. When the reads agree on a base and both show the same secondary peak, the consensus keeps the agreed base and **With ambiguity codes** adds the second one. A peak in only one read is often noise, so it stays in the peak table. The demo can therefore show a secondary peak without an IUPAC ambiguity code in its consensus.

Click an `N` in the FASTA view to inspect its chromatogram positions when the read data supplies a trace link. Use **Copy FASTA** or **Download .fasta** for a clean sequence, or export the complete text report.

**NCBI BLASTn** and **NCBI BLASTx** open a new tab with the selected FASTA already filled in. BLASTn searches nucleotide databases. BLASTx translates the DNA and searches protein databases. Choose your search options and click **BLAST** on the NCBI page. Editing reads, primers, or settings disables these actions until you run **Analyze** again. [NCBI BLAST program guide](https://blast.ncbi.nlm.nih.gov/blast/BLAST_guide.pdf)

**Overlap validation failed** means the overlap did not meet the criteria for High confidence. Full Merge and Primer-Trimmed FASTAs stay available when they contain sequence. Separate warning boxes flag failed overlap, all-`N` sequences, and results supported mostly by one read. The downloadable report gives the overlap details and notes identical uploads, which supply evidence from one read.

Earlier design proposals are recorded in the [results interface plan](docs/UI_IMPROVEMENT_PLAN.md).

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
| `1.2.0` | `2682f69` | Assembly evidence, links to original trace bases, prefilled BLAST, and single-site primer matching. |
| `1.3.0` | `v1.3.0` | Single-read analysis, read FASTAs, manual trimming, consensus edits, and a reset for analysis settings. |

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
