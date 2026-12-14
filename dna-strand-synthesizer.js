'use strict';

/**
 * @file 11-dna-strand-synthesizer.js
 * @description DNA utilities: validation, reverse complement, mRNA
 * transcription, and codon-by-codon translation to amino acids using the
 * standard genetic code. Run with
 * `node 20-unique-codes/11-dna-strand-synthesizer.js`.
 */

/** DNA base -> complementary base (Watson-Crick pairing). @type {Object<string, string>} */
const COMPLEMENT = { A: 'T', T: 'A', C: 'G', G: 'C' };

/**
 * Standard genetic code: RNA codon -> three-letter amino-acid name.
 * `*` denotes a stop codon; `M` (AUG) doubles as the start codon.
 * @type {Object<string, string>}
 */
const CODON_TABLE = {
  UUU: 'Phe', UUC: 'Phe', UUA: 'Leu', UUG: 'Leu',
  CUU: 'Leu', CUC: 'Leu', CUA: 'Leu', CUG: 'Leu',
  AUU: 'Ile', AUC: 'Ile', AUA: 'Ile', AUG: 'Met',
  GUU: 'Val', GUC: 'Val', GUA: 'Val', GUG: 'Val',
  UCU: 'Ser', UCC: 'Ser', UCA: 'Ser', UCG: 'Ser',
  CCU: 'Pro', CCC: 'Pro', CCA: 'Pro', CCG: 'Pro',
  ACU: 'Thr', ACC: 'Thr', ACA: 'Thr', ACG: 'Thr',
  GCU: 'Ala', GCC: 'Ala', GCA: 'Ala', GCG: 'Ala',
  UAU: 'Tyr', UAC: 'Tyr', UAA: '*', UAG: '*',
  CAU: 'His', CAC: 'His', CAA: 'Gln', CAG: 'Gln',
  AAU: 'Asn', AAC: 'Asn', AAA: 'Lys', AAG: 'Lys',
  GAU: 'Asp', GAC: 'Asp', GAA: 'Glu', GAG: 'Glu',
  UGU: 'Cys', UGC: 'Cys', UGA: '*', UGG: 'Trp',
  CGU: 'Arg', CGC: 'Arg', CGA: 'Arg', CGG: 'Arg',
  AGU: 'Ser', AGC: 'Ser', AGA: 'Arg', AGG: 'Arg',
  GGU: 'Gly', GGC: 'Gly', GGA: 'Gly', GGG: 'Gly',
};

/**
 * Validate and normalise a DNA sequence.
 * @param {string} sequence - DNA string (whitespace ignored, case-insensitive).
 * @returns {string} Uppercase sequence containing only A, C, G, T.
 */
function validateSequence(sequence) {
  if (typeof sequence !== 'string') throw new TypeError('sequence must be a string');
  const clean = sequence.replace(/\s+/g, '').toUpperCase();
  if (clean.length === 0) throw new RangeError('sequence must not be empty');
  const bad = [...clean].find((ch) => !(ch in COMPLEMENT));
  if (bad) throw new SyntaxError(`invalid DNA base ${JSON.stringify(bad)} (expected A/C/G/T)`);
  return clean;
}

/**
 * Build the complementary strand (A<->T, C<->G), same direction.
 * @param {string} sequence - Coding DNA sequence.
 * @returns {string} Complementary strand.
 */
function complementStrand(sequence) {
  return [...validateSequence(sequence)].map((base) => COMPLEMENT[base]).join('');
}

/**
 * Build the reverse complement (complement read in reverse), the form
 * usually compared when matching strands in opposite orientations.
 * @param {string} sequence - DNA sequence.
 * @returns {string} Reverse-complement strand.
 */
function reverseComplement(sequence) {
  return [...complementStrand(sequence)].reverse().join('');
}

/**
 * Transcribe coding DNA to mRNA: templates pair A->U, T->A, C->G, G->C.
 * @param {string} codingDna - Coding (sense) DNA sequence.
 * @returns {string} mRNA sequence using uracil instead of thymine.
 */
function transcribeToMrna(codingDna) {
  const coding = validateSequence(codingDna);
  // mRNA matches the coding strand except T becomes U.
  return coding.replace(/T/g, 'U');
}

/**
 * Transcribe a template strand to mRNA (template base pairs with its complement).
 * @param {string} templateDna - Template (antisense) DNA sequence.
 * @returns {string} mRNA sequence read 5'->3'.
 */
function transcribeTemplate(templateDna) {
  const template = validateSequence(templateDna);
  const pair = { A: 'U', T: 'A', C: 'G', G: 'C' };
  return [...template].map((base) => pair[base]).join('');
}

/**
 * Translate an mRNA sequence into amino acids, stopping at the first stop codon.
 * @param {string} mrna - mRNA sequence (A/C/G/U only).
 * @returns {{protein: string[], codons: string[], stopped: boolean}} Amino-acid names,
 *   the codons used, and whether translation ended at a stop codon (vs running out of bases).
 */
function translateMrna(mrna) {
  if (typeof mrna !== 'string') throw new TypeError('mrna must be a string');
  const clean = mrna.replace(/\s+/g, '').toUpperCase();
  if (!/^[ACGU]*$/.test(clean)) throw new SyntaxError('mRNA may contain only A, C, G, U');
  const codons = [];
  const protein = [];
  let stopped = false;
  for (let i = 0; i + 3 <= clean.length; i += 3) {
    const codon = clean.slice(i, i + 3);
    const aminoAcid = CODON_TABLE[codon];
    if (aminoAcid === '*') { stopped = true; break; }
    codons.push(codon);
    protein.push(aminoAcid);
  }
  return { protein, codons, stopped };
}

/**
 * GC content percentage of a DNA sequence.
 * @param {string} sequence - DNA sequence.
 * @returns {number} Percentage (0..100) of G/C bases, rounded to 1 decimal.
 */
function gcContent(sequence) {
  const clean = validateSequence(sequence);
  const gc = [...clean].filter((b) => b === 'G' || b === 'C').length;
  return Math.round((gc / clean.length) * 1000) / 10;
}

/**
 * Demo entry point printed when run directly with Node.js.
 * @returns {void}
 */
function main() {
  // Coding strand: AUG start (ATG) ... UAA stop (TAA in DNA).
  const dna = 'ATG' + 'GCT' + 'TCT' + 'GGA' + 'TAA';
  console.log('Coding DNA       :', dna);
  console.log('Complement       :', complementStrand(dna));
  console.log('Reverse complement:', reverseComplement(dna));
  const mrna = transcribeToMrna(dna);
  console.log('mRNA             :', mrna);
  console.log('Template (=TAC coding pair) mRNA check:', transcribeTemplate(complementStrand(dna)) === mrna);
  const { protein, codons, stopped } = translateMrna(mrna);
  console.log(`Codons           : ${codons.join(' ')}`);
  console.log(`Protein          : ${protein.join('-')} (stopped at stop codon: ${stopped})`);
  console.log(`GC content       : ${gcContent(dna)}%`);
}

if (require.main === module) main();

module.exports = {
  CODON_TABLE, validateSequence, complementStrand, reverseComplement,
  transcribeToMrna, transcribeTemplate, translateMrna, gcContent,
};
