import test from 'node:test';
import assert from 'node:assert/strict';
import { readAssemblyAlignment, assemblyOutputView, assemblyTraceSite, extractReadAlignment, extractPrimerReadAlignment, renderReadCoverageHtml, renderAlignmentHtml, renderAlignmentStats, renderConsensusHtml, extractConflictSites, outputConflictSites, primerTrimNotice, extractSecondaryPeaks, renderSecondaryPeaksHtml, renderPrimerAlignmentHtml, displayAnalysisWarnings, mixedSignals, mixedSignalOf } from '../src/scripts/results.js';
import { extractCleanFasta, renderReportHtml, wrapFastaSeq } from '../src/scripts/sequtils.js';

const alignment = [
  'forward         11 ACGT-NRY 17',
  '                  ||.|  ||',
  'reverse_rc       9 ACTTANRY 16',
  '',
  'forward         18 GCTA 21',
  '                  ||||',
  'reverse_rc      17 GCTA 20',
].join('\n');
const report = `>consensus\nACGTNRYGCTA\n\n# Identity: 9/12 (75.0%)\n# Gaps: 1/12 (8.3%)\n# Forward primer anchored span [2 - 25], trimmed 5' ---> [25].\n${alignment}\n\n# Significant secondary peaks\n# 25 21 G A 45\n`;

test('authoritative spans resolve repeated sequences and carry exact original trace positions', () => {
  const outputs = { consensus_full: '>full\nACGTACGTACGT\n', primer_trim: '>primer\nACGT\n' };
  const model = readAssemblyAlignment({ overlap_passed: true, orientation: 'reverse', alignment: {
    schema_version: 1, forward: 'ACGTACGTACGT', reverse: 'ACGT-CGTACGT', overlap_span: [0, 12],
    outputs: { consensus_full: { span: [0, 12] }, primer_trim: { span: [4, 8] } },
    conflicts: [{ column: 4, forward_position: 9, reverse_position: null, forward_phred: 25, reverse_phred: null }],
  } }, outputs);
  const view = assemblyOutputView(model, 'primer_trim');
  assert.match(view.alignment.text, /^forward\s+5 ACGT 8/m);
  assert.match(view.alignment.text, /^reverse\s+5 -CGT 7/m);
  assert.deepEqual(view.conflicts.rows, [{ position: 1, alignmentPosition: 1, forwardPosition: 9,
    reversePosition: null, reverseComplemented: false, forwardPhred: 25, reversePhred: null,
    forwardBase: 'A', reverseBase: '-', consensusBase: 'A' }]);
  assert.match(renderPrimerAlignmentHtml(outputs.primer_trim, outputs.consensus_full, model), /Consensus.*5–8/);
});

test('uncalled consensus bases map to original reads across overhangs, gaps and output crops', () => {
  const outputs = { consensus_full: '>full\nNNNNNGTA\n', primer_trim: '>primer\nNNNG\n' };
  const summary = { orientation: 'revcomp', trim_f: [4, 9, 15], trim_r: [2, 9, 12], alignment: {
    schema_version: 1, forward: '--AC-GTT', reverse: 'TG-CAGTA', overlap_span: [2, 8],
    outputs: { consensus_full: { span: [0, 8] }, primer_trim: { span: [2, 6] } },
  } };
  const locations = view => view.uncalled.map(site => [site.position, site.forwardPosition, site.reversePosition]);
  const model = readAssemblyAlignment(summary, outputs);
  assert.deepEqual(locations(assemblyOutputView(model, 'consensus_full')), [
    [1, null, 9], [2, null, 8], [3, 5, null], [4, 6, 7], [5, null, 6],
  ]);
  const primer = assemblyOutputView(model, 'primer_trim');
  assert.deepEqual(locations(primer), [[1, 5, null], [2, 6, 7], [3, null, 6]]);
  assert.deepEqual(assemblyTraceSite(model, 'primer_trim', 4), {
    position: 4, forwardPosition: 7, reversePosition: 5, reverseComplemented: false,
    forwardBase: 'G', reverseBase: 'G',
  });
  const markup = renderConsensusHtml(outputs.primer_trim, primer.conflicts.rows, primer.uncalled);
  assert.equal((markup.match(/class="uncalled-base"/g) || []).length, 3);
  assert.equal(markup.replace(/<[^>]*>/g, '').replaceAll('&gt;', '>'), outputs.primer_trim);

  const unknown = readAssemblyAlignment({ ...summary, trim_f: null, trim_r: [0, 10, 12] }, outputs);
  assert.deepEqual(locations(assemblyOutputView(unknown, 'primer_trim')), []);
});

const primerReport = `>trimmed
TTGCAAGCTTAGGC

# Forward primer anchored span [1 - 4], trimmed 5' ---> [4].
# Reverse primer anchored span [19 - 22], trimmed [19] ---> 3' side.
# Primer Forward Alignment
consensus       1 ACGT    4
                  || |
primer_f        1 AC-T    3
# Primer Reverse Alignment (using Reverse Complement of primer)
consensus       1 TGCA    4
                  ||||
primer_r_rc     1 TGCA    4
`;

test('unavailable screening is distinct from a negative result', () => {
  const report = '# Secondary-peak screening unavailable for "Forward Chromatogram"\n# No significant secondary peak in "Reverse Chromatogram"';
  const html = renderSecondaryPeaksHtml(report);
  assert.match(html, /Forward: secondary peaks could not be screened/);
  assert.match(html, /Reverse: no significant secondary peaks detected/);
});
const primerFull = '>full\nACGTTTGCAAGCTTAGGCTGCA\n';

test('primer map uses server anchors and retained span with full-merge alignment coordinates', () => {
  const html = renderPrimerAlignmentHtml(primerReport, primerFull);
  const text = html.replace(/<[^>]*>/g, '');
  assert.match(text, /Primer F →1–4/);
  assert.match(text, /Primer R ←19–22/);
  assert.match(text, /Consensus5–18/);
  assert.match(text, /Full merge\s+19 TGCA 22/);
  assert.match(text, /Primer R RC\s+1 TGCA 4/);
  assert.match(html, /AC<span class="aln-gap">-<\/span>T/);
  assert.match(html, /AC<span class="aln-gap">G<\/span>T/);
  assert.match(html, /class="map-site map-gap"[^>]*title="Gap: Full merge 3"/);
  assert.doesNotMatch(text, /anchored span|trimmed 5/);
});

test('primer map handles fallback ends, missing alignments, and invalid anchors without inventing sites', () => {
  const single = primerReport.replace(/# Reverse primer anchored span[^\n]*\n/, '');
  assert.match(renderPrimerAlignmentHtml(single, primerFull), /Consensus<\/span>.*5–18/);
  assert.doesNotMatch(renderPrimerAlignmentHtml(single, primerFull), /Primer R ←/);
  assert.match(renderPrimerAlignmentHtml('# Forward primer anchored span [1 - 4]', primerFull), /did not include a base alignment/);
  for (const source of ['', '# Forward primer anchored span [0 - 4]', '# Reverse primer anchored span [19 - 999]']) {
    assert.match(renderPrimerAlignmentHtml(source, primerFull), /No primer binding sites to display/);
    assert.doesNotMatch(renderPrimerAlignmentHtml(source, primerFull), /primer-map-track/);
  }
  const reverseOnly = primerReport.replace(/# Forward primer anchored span[^\n]*\n/, '');
  assert.match(renderPrimerAlignmentHtml(reverseOnly, primerFull), /Consensus<\/span>.*5–18/);
  const mismatch = primerReport.replace('|| |', '|| .').replace('AC-T', 'AC-A');
  assert.match(renderPrimerAlignmentHtml(mismatch, primerFull), /<span class="aln-mismatch">A<\/span>/);
});

test('read alignment preserves server coordinates and spacing while excluding FASTA and commentary', () => {
  assert.deepEqual(extractReadAlignment(report.replace(/\n/g, '\r\n')), {
    text: alignment, identity: '9/12 (75.0%)', gaps: '1/12 (8.3%)',
  });
  assert.equal(extractCleanFasta(report).seq, 'ACGTNRYGCTA');
});

test('missing, malformed, and primer-only alignments are not presented as read alignments', () => {
  for (const value of [undefined, '# No correct alignment possible', '# Identity: 99%\n',
    'forward 1 ACGT 4\n||||\nreverse_rc 1 AC 2',
    'consensus 1 ACGT 4\n||||\nprimer_f 1 ACGT 4',
    'forward 1 ACGT 4\n<script>alert(1)</script>\nreverse_rc 1 ACGT 4']) {
    assert.deepEqual(extractReadAlignment(value), { text: '', identity: '', gaps: '' });
  }
});

test('alignment highlights differences and gaps without shifting columns or marking labels', () => {
  const html = renderAlignmentHtml(alignment);
  assert.equal(html.replace(/<[^>]*>/g, ''), alignment);
  assert.match(html, /<span class="aln-mismatch">G<\/span>/);
  assert.match(html, /<span class="aln-gap">-<\/span>/);
  assert.match(html, /<span class="uncalled">N<\/span>/);
  assert.match(html, /<span class="amb">R<\/span>/);
  assert.ok(html.startsWith('forward         11 '));
  assert.equal(renderAlignmentHtml('<img src=x onerror=alert(1)> &'), '&lt;img src=x onerror=alert(1)&gt; &amp;');
});

const result = {
  request: { primers: { forward: 'ACGTACGTAC', reverse: 'ACGTACGTAC' } },
  outputs: { primer_trim: report, consensus_full: report.replace('ACGTNRYGCTA', 'TTACGTNRYGCTAGG') },
  overlapPassed: true,
  analysis: { primer_outcomes: {
    forward: { status: 'matched', message: 'Forward primer anchored span [2 - 25], trimmed 5′.' },
    reverse: { status: 'matched', message: 'Reverse primer anchored span [408 - 428].' },
  } },
};
test('a missing primer match is explained without repeating report coordinates', () => {
  assert.equal(primerTrimNotice(result), '');
  const fallback = structuredClone(result);
  fallback.analysis.primer_outcomes.reverse = { status: 'fallback', message: 'Reverse primer did not anchor; fallback boundaries used.' };
  assert.equal(primerTrimNotice(fallback), 'Only the forward primer was used. The reverse primer had no single usable match. The other end follows the read overlap.');
});

test('older reports distinguish an unused primer from the sequence that was kept', () => {
  const legacy = { ...result, analysis: null, outputs: { consensus_full: report, primer_trim: '>trimmed\nACGTNRYGCTA\n\n# Forward primer not matched.\n' } };
  assert.equal(primerTrimNotice(legacy), 'No primer trim was applied. See Full merge for the sequence.');
  legacy.outputs.primer_trim = '>trimmed\nACGT\n';
  assert.equal(primerTrimNotice(legacy), 'No primer was used for trimming. This sequence keeps the part covered by both reads.');
  legacy.outputs.primer_trim = '>trimmed\n\n# Forward primer not matched.\n';
  assert.equal(primerTrimNotice(legacy), 'No primer could be used to trim this result.');
  delete legacy.outputs.primer_trim;
  assert.equal(primerTrimNotice(legacy), '');
});

test('masked N and IUPAC highlighting does not change the exported FASTA', () => {
  const fasta = extractCleanFasta(report).fasta;
  const html = renderReportHtml(fasta);
  assert.match(html, /<span class="uncalled">N<\/span>/);
  assert.match(html, /<span class="amb">R<\/span>/);
  assert.equal(html.replace(/<[^>]*>/g, '').replace(/&gt;/g, '>'), fasta);
});


test('a single supplied primer explains where the other trim boundary came from', () => {
  const single = structuredClone(result);
  single.request.primers.reverse = null;
  single.analysis.primer_outcomes.reverse = { status: 'omitted', message: 'Reverse primer not supplied.' };
  assert.equal(primerTrimNotice(single), 'Only the forward primer was used. The other end follows the read overlap.');
});

test('the applied primer site shows mismatches and gaps at full-merge positions', () => {
  const full = 'ACGTACGTACGT';
  const outputs = {
    consensus_full: `>full\n${full}\n`,
    primer_trim: '>trimmed\nACGT\n\n# Primer Forward Alignment\nconsensus       1 AC-GT     4\n                  .| ||\nprimer_f        1 TCAGT     5\n',
  };
  const model = readAssemblyAlignment({ alignment: {
    schema_version: 1, forward: full, reverse: full,
    outputs: { consensus_full: { span: [0, 12] }, primer_trim: { span: [8, 12] } },
    primer_sites: { forward: [4, 8] },
    primer_candidates: { forward: [{ span: [0, 4], score: 8 }, { span: [4, 8], score: 8 }] },
  } }, outputs);
  const html = renderPrimerAlignmentHtml(outputs.primer_trim, outputs.consensus_full, model);
  assert.equal((html.match(/class="primer-map-segment primer-binding"/g) || []).length, 1);
  assert.doesNotMatch(html, /<button/);
  assert.match(html, /map-mismatch[^>]*title="Mismatch: Full merge 5"/);
  assert.match(html, /map-boundary-gap[^>]*title="Gap: Full merge between 6 and 7"/);
  assert.match(html, /Consensus<\/span>.*9–12/);
});


const peakReport = `>sample\nACGTRYSWACGT\n\n# ==== Significant secondary peaks in Forward Chromatogram:
#
# F.ab1_pos    Position  Primary_base  Sec_base  Peak_size(%)
# 31           5         A             G         41
# 42           7         G             C         55
#
#=======================================

# ==== Significant secondary peaks in Reverse Chromatogram:
# Note: R.ab1_pos refers to the Reverse Complement of Reverse .ab1 read position
#
# R.ab1_pos    Position  Primary_base  Sec_base  Peak_size(%)
# 28           5         G             A         37
#
#=======================================

# ==== Conflicts:
# 31 28 5 A 42 G 40 'R'
`;

test("secondary peaks preserve each report's consensus coordinates, trace positions, bases and ratios", () => {
  const parsed = extractSecondaryPeaks(peakReport.replace(/\n/g, '\r\n'));
  assert.equal(parsed.forward.status, 'detected');
  assert.deepEqual(parsed.forward.rows, [
    { tracePosition: '31', position: '5', primary: 'A', secondary: 'G', percentage: '41' },
    { tracePosition: '42', position: '7', primary: 'G', secondary: 'C', percentage: '55' },
  ]);
  assert.deepEqual(parsed.reverse.rows, [{ tracePosition: '28', position: '5', primary: 'G', secondary: 'A', percentage: '37' }]);
  assert.match(parsed.reverse.note, /Reverse Complement/);
  assert.equal(extractReadAlignment(peakReport).text, '');
});

test('explicit no-peak results stay distinct from missing or malformed secondary-peak data', () => {
  const none = '# No significant secondary peak in "Forward Chromatogram"\n\n# No significant secondary peak in "Reverse Chromatogram"';
  assert.equal(extractSecondaryPeaks(none).forward.status, 'none');
  assert.equal(extractSecondaryPeaks(none).reverse.status, 'none');
  assert.equal(extractSecondaryPeaks('').forward.status, 'unavailable');
  const malformed = '# ==== Significant secondary peaks in Forward Chromatogram:\n# invalid row\n#=======================================';
  assert.equal(extractSecondaryPeaks(malformed).forward.status, 'unavailable');
  assert.match(renderSecondaryPeaksHtml(none), /no significant secondary peaks detected/);
  assert.match(renderSecondaryPeaksHtml(''), /were not included/);
});

test('partial peak screening reports retained coverage and keeps detected rows', () => {
  const partialForward = '# Secondary-peak screening partial for "Forward Chromatogram": 3 of 12 read bases screened.';
  const partialReverse = '# Secondary-peak screening partial for "Reverse Chromatogram": 2 of 15 read bases screened.';
  const missing = '# Secondary-peak screening unavailable for "Reverse Chromatogram" in this output.';
  const noPeaks = renderSecondaryPeaksHtml(`${partialForward} No significant secondary peaks in the screened bases.\n${missing}`);
  assert.match(noPeaks, /Forward: screened 3 of 12 read bases.*No significant secondary peaks.*screened bases/);
  assert.match(noPeaks, /Reverse: secondary peaks could not be screened/);
  assert.doesNotMatch(noPeaks, /were not included/);
  const withPeaks = renderSecondaryPeaksHtml(`${partialForward}\n${peakReport}\n${partialReverse}`);
  assert.equal((withPeaks.match(/<tr>/g) || []).length, 4);
  assert.match(withPeaks, /Forward: screened 3 of 12 read bases/);
  assert.match(withPeaks, /Reverse: screened 2 of 15 read bases/);
  assert.doesNotMatch(withPeaks, /No significant secondary peaks/);
  assert.doesNotMatch(renderSecondaryPeaksHtml(partialForward), /No significant secondary peaks/);
});

test('secondary-peak rendering is separate from alignment and safely escapes report notes', () => {
  const html = renderSecondaryPeaksHtml(peakReport + '# <script>alert(1)</script>');
  assert.equal((html.match(/<tr>/g) || []).length, 4);
  assert.match(html, /41%/);
  assert.doesNotMatch(html, /<script>|Conflicts/);
  const maliciousNote = peakReport.replace('R.ab1_pos refers', '<img src=x onerror=alert(1)> refers');
  assert.match(renderSecondaryPeaksHtml(maliciousNote), /&lt;img/);
  assert.doesNotMatch(renderSecondaryPeaksHtml(maliciousNote), /<img/);
});

const conflictReport = `>merged
TTACGTACG

# Identity: 5/9 (55.6%)
# Gaps: 3/9 (33.3%)
forward 1 --ACG-ACG 6
            ||. |||
reverse_rc 1 TTACATACG 9

# ==== Conflicts:
# Note: R.ab1_pos refers to the Reverse Complement of Reverse .ab1 read position
# F.ab1_pos R.ab1_pos Position F_read F_phred R_read R_phred Using
# inbetween 9-10 21 1 - - T 40 'T'
# 12 25 5 G 40 A 30 'G'
# inbetween 12-13 26 6 - - T 40 'T'
#
#=======================================
`;

test('conflict navigation keeps absolute trace positions and excludes single-read ends', () => {
  const { available, rows } = extractConflictSites(conflictReport);
  assert.equal(available, true);
  assert.deepEqual(rows.map(r => [r.position, r.forwardPosition, r.reversePosition]), [[5, 12, 25], [6, null, 26]]);
  assert.equal(rows[0].reverseComplemented, true);
  assert.equal(extractConflictSites(conflictReport.replaceAll('reverse_rc', 'reverse').replace(/# Note:.*\n/, '')).rows[0].reverseComplemented, false);
  assert.equal(extractConflictSites('').available, false);
  assert.deepEqual(extractConflictSites('# No conflicts found.'), { available: true, rows: [] });
});

test('primer-trimmed conflict positions follow the cropped alignment while preserving trace positions', () => {
  const mapped = outputConflictSites('>trimmed\nCGTAC\n', conflictReport, true);
  assert.deepEqual(mapped.rows.map(r => [r.position, r.alignmentPosition, r.forwardPosition, r.reversePosition]), [[2, 2, 12, 25], [3, 3, null, 26]]);
  assert.deepEqual(outputConflictSites('>trimmed\nACG\n', conflictReport, true), { available: false, rows: [] });
  assert.deepEqual(outputConflictSites('>trimmed\nGGGG\n', conflictReport, true), { available: false, rows: [] });
  assert.deepEqual(outputConflictSites('', conflictReport, true), { available: false, rows: [] });
});

test('primer-trimmed read alignment crops columns, retains read coordinates, and recalculates metrics', () => {
  const trimmed = extractPrimerReadAlignment('>trimmed\nCGTAC\n', conflictReport);
  assert.match(trimmed.text, /forward\s+2 CG-AC 5/);
  assert.match(trimmed.text, /reverse_rc\s+4 CATAC 8/);
  assert.equal(trimmed.identity, '3/5 (60.0%)');
  assert.equal(trimmed.gaps, '1/5 (20.0%)');
  assert.equal(extractPrimerReadAlignment('>trimmed\nACG\n', conflictReport).text, '');
  assert.equal(extractPrimerReadAlignment('>trimmed\nCGTAC\n', '>full\nTTACGTACG\n').text, '');
  const anchored = '>trimmed\nACG\n\n# Forward primer anchored span [1 - 6]\n';
  assert.match(extractPrimerReadAlignment(anchored, conflictReport).text, /forward\s+4 ACG 6/);
  const sites = outputConflictSites('>trimmed\nCGTAC\n', conflictReport, true).rows;
  const html = renderAlignmentHtml(trimmed.text, sites);
  assert.equal((html.match(/data-conflict-index="0"/g) || []).length, 3);
  assert.equal(html.replace(/<[^>]*>/g, ''), trimmed.text);
});

test('primer-trimmed alignment reflows across server block boundaries without shifting read positions', () => {
  const sequence = 'ACGT'.repeat(40);
  const blocks = [];
  for (let offset = 0; offset < sequence.length; offset += 60) {
    const bases = sequence.slice(offset, offset + 60);
    blocks.push(`forward ${offset + 1} ${bases} ${offset + bases.length}\n${'|'.repeat(bases.length)}\nreverse_rc ${offset + 1} ${bases} ${offset + bases.length}`);
  }
  const full = `>full\n${sequence}\n\n${blocks.join('\n\n')}`;
  const trimmed = `>trimmed\n${sequence.slice(25, 140)}\n\n# Forward primer anchored span [1 - 25]\n# Reverse primer anchored span [141 - 160]\n`;
  const alignment = extractPrimerReadAlignment(trimmed, full);
  const rows = alignment.text.split('\n').filter(line => line.startsWith('forward'));
  assert.deepEqual(rows.map(line => line.match(/\d+\s+([A-Z-]+)\s+\d+/)[1].length), [60, 55]);
  assert.match(rows[0], /forward\s+26 .* 85$/);
  assert.match(rows[1], /forward\s+86 .* 140$/);
  assert.equal(alignment.identity, '115/115 (100.0%)');
  const html = renderPrimerAlignmentHtml(trimmed, full);
  assert.match(html.replace(/<[^>]*>/g, ''), /Forward →1–160Primer R ←141–160Reverse ←1–160Primer F →1–25Consensus26–140/);
  assert.match(html, /<i class="primer-binding"><\/i>Primer/);
  assert.match(html, /NNNN/);
});

test('full-merge map shows read coverage and overlap with one solid length dimension', () => {
  const html = renderReadCoverageHtml(conflictReport);
  const text = html.replace(/<[^>]*>/g, '');
  assert.match(text, /Forward →3–9/);
  assert.match(text, /Reverse ←1–9/);
  assert.match(text, /Consensus1–9/);
  assert.match(html, /class="primer-map-axis"><span>9 bp<\/span>/);
  assert.equal(renderReadCoverageHtml('>full\nACGT\n'), '');
  assert.equal(renderReadCoverageHtml(conflictReport.replace('TTACGTACG', 'TTACGTAC')), '');
});

test('high-confidence map marks only the retained overlap and never marks a rejected region', () => {
  const html = renderReadCoverageHtml(conflictReport, '>strict\nACGTACG\n');
  assert.match(html, /class="map-boundaries"/);
  assert.match(html.replace(/<[^>]*>/g, ''), /Consensus3–9/);
  assert.doesNotMatch(html, /Vertical lines mark/);
  assert.match(html, /left:22\.222/);
  assert.equal((html.match(/class="map-excluded"/g) || []).length, 1);
  const rejected = renderReadCoverageHtml(conflictReport, '>strict\n\n');
  assert.doesNotMatch(rejected, /class="map-selected"/);
  assert.match(rejected, /No high-confidence region was retained/);
  const unavailable = renderReadCoverageHtml(conflictReport, '>strict\nGGGG\n');
  assert.doesNotMatch(unavailable, /class="map-selected"/);
  assert.match(unavailable, /could not be located reliably/);
});

test('coverage bars mark mixed bases, mismatches, internal gaps and Ns without classifying overhangs as gaps', () => {
  const full = '>full\nAARGTNCG\n\nforward 1 --AGTNCG 6\n            ||. ||\nreverse_rc 1 AAGC-ACG 7\n';
  const html = renderReadCoverageHtml(full);
  assert.match(html, /class="map-site map-mixed"[^>]*title="Mixed base: Full merge 3"/);
  assert.match(html, /class="map-site map-mismatch"[^>]*title="Mismatch: Full merge 4"/);
  assert.match(html, /class="map-site map-gap"[^>]*title="Gap: Full merge 5"/);
  const rows = [...html.matchAll(/<div class="primer-map-row">([\s\S]*?)<\/div>/g)].map(match => match[1]);
  assert.doesNotMatch(rows[0], /map-gap/);
  assert.match(rows[1], /map-gap/);
  assert.doesNotMatch(rows[2], /map-gap/);
  assert.match(html, /class="map-site map-uncalled"[^>]*title="Uncalled base: Full merge 6"/);
  assert.doesNotMatch(html, /title="Gap: Full merge [12](?:–|\")/);
  assert.match(html, /class="map-selected" style="left:0%;width:100%"/);
  assert.doesNotMatch(html, /class="map-excluded"/);
  const primer = '>trimmed\nRGTN\n\n# Forward primer anchored span [1 - 2]\n# Reverse primer anchored span [7 - 8]\n';
  const primerMap = renderPrimerAlignmentHtml(primer, full);
  assert.equal((primerMap.match(/class="map-excluded"/g) || []).length, 2);
  assert.match(primerMap, /class="map-selected" style="left:25%;width:50%"/);
  assert.match(primerMap, /class="map-site map-mixed"/);
});

test('clickable conflicts preserve FASTA and alignment text including gaps and columns', () => {
  const sites = extractConflictSites(conflictReport).rows;
  const fasta = extractCleanFasta(conflictReport).fasta;
  const markup = renderConsensusHtml(fasta, sites);
  assert.equal(markup.replace(/<[^>]*>/g, '').replaceAll('&gt;', '>'), fasta);
  assert.equal((markup.match(/<button /g) || []).length, 2);
  const readAlignment = extractReadAlignment(conflictReport).text;
  const html = renderAlignmentHtml(readAlignment, sites);
  assert.equal(html.replace(/<[^>]*>/g, ''), readAlignment);
  assert.equal((html.match(/<button /g) || []).length, 4);
  assert.match(html, /consensus base 5/);
  assert.equal(renderConsensusHtml('>x<img>\nNRY\n').includes('<img>'), false);
  const mixed = renderConsensusHtml('>x\nACRTN\n', [], [], { mixed: true });
  assert.deepEqual([...mixed.matchAll(/data-consensus-position="(\d+)"/g)].map(match => match[1]), ['3']);
  assert.match(mixed, /aria-label="Inspect mixed base R at consensus base 3"/);
  assert.equal(renderConsensusHtml('>x\nACRTN\n').includes('data-consensus-position'), false);
});

test('deleted bases stay visible in the FASTA view, but are not part of its text', () => {
  const automatic = `${'ACGT'.repeat(15)}GGCATN`, edits = new Map([[1, '-'], [61, '-'], [62, '-'], [64, 'C'], [66, '-'], [59, '-']]);
  const fasta = `>x_edited\n${wrapFastaSeq([...automatic].map((base, i) => edits.get(i + 1)?.replace('-', '') ?? base).join(''))}\n`;
  const sites = [2, 63, 66].map(position => ({ position, forwardBase: automatic[position - 1], reverseBase: '-' }));
  const markup = renderConsensusHtml(fasta, sites, [{ position: 66 }], { edits, automatic });
  assert.equal(markup.replace(/<[^>]*>/g, '').replaceAll('&gt;', '>'), fasta, 'copying the text gives the exported FASTA');
  assert.deepEqual([...markup.matchAll(/deleted-base" data-consensus-position="(\d+)"\s+data-base="(.)"/g)].map(([, position, base]) => position + base),
    ['1A', '59G', '61G', '62G', '66N']);
  // The other bases keep the positions of the automatic sequence.
  assert.deepEqual([...markup.matchAll(/data-conflict-index="(\d)"[^>]*consensus base (\d+)[^>]*><span[^>]*>(.)/g)].map(match => match.slice(1)),
    [['0', '2', 'C'], ['1', '63', 'C']]);
  assert.match(markup, /aria-label="Review edited base 64"><span class="manual-base">C</);
});

test('alignment metric cards retain report denominators and safely handle legacy values', () => {
  const html = renderAlignmentStats(extractReadAlignment(conflictReport));
  assert.match(html, /55.6%/);
  assert.match(html, /5 \/ 9 alignment columns/);
  assert.match(html, /33.3%/);
  assert.equal(renderAlignmentStats({}), '');
  assert.doesNotMatch(renderAlignmentStats({ identity: '<img src=x>' }), /<img/);
});

test('current and legacy overlap validation warnings are shortened for display', () => {
  const warnings = [
    'WARNING: No statistically significant overlap found between Forward and Reverse reads (candidate overlap 15 bp, 8 matches) — High Confidence Consensus is empty; verify both files come from the same amplicon.',
    'WARNING: Overlap validation failed. At least 20 informative positions are required.',
    'WARNING: Forward and reverse reads do not overlap after quality trimming — High Confidence Consensus is empty, and Full Merge joins non-overlapping reads.',
    'Review mixed bases before use.',
  ];
  assert.deepEqual(displayAnalysisWarnings(warnings), [
    'WARNING: Overlap validation failed.', 'WARNING: Overlap validation failed.',
    warnings[2], warnings[3],
  ]);
  assert.match(warnings[0], /candidate overlap 15 bp/);
});

test('a warning about continuing double peaks leads to the read it describes', () => {
  const part = indel_size => ({ mixed_signal: { first_base: 203, last_base: 445, double_peaks: 0.73, indel_size } });
  const reads = { forward: part(14), reverse: part(null) };
  const warning = read => `WARNING: Double peaks continue through .ab1 bases 203–445 of the ${read} (73% of them).`;
  assert.deepEqual(mixedSignalOf(warning('forward read'), reads), { direction: 'forward', first: 203, last: 445, indelSize: 14 });
  assert.equal(mixedSignalOf(warning('reverse read'), reads).direction, 'reverse');
  assert.equal(mixedSignalOf(warning('read'), { forward: part(14) }).direction, 'forward');
  assert.equal(mixedSignalOf(warning('forward read').replace('203', '20'), reads), undefined);
  assert.equal(mixedSignalOf('WARNING: Overlap validation failed.', reads), undefined);
  // Clean reads carry null, and older servers send no read facts.
  assert.deepEqual(mixedSignals({ forward: { mixed_signal: null }, reverse: {} }), []);
  assert.deepEqual([mixedSignals(undefined), mixedSignalOf(warning('read'), undefined)], [[], undefined]);
});

test('alignment differences use the same highlight across both reads and the marker row', () => {
  const text = 'forward 1 AN-C 3\n          |   \nreverse 1 ACGT 4';
  const html = renderAlignmentHtml(text);
  assert.equal(html.replace(/<[^>]*>/g, ''), text);
  for (const className of ['uncalled', 'aln-gap', 'aln-mismatch']) {
    assert.equal((html.match(new RegExp(`class="${className}"`, 'g')) || []).length, 3);
  }
});
