# AI USE LOG

<!-- SECB3203 prompt log. Policy: PROPOSED - for approval by the SECB3203 course team before circulation to students. Fill in, then run: python tools/check_ai_log.py AI_USE_LOG.md --assessment <key> -->

- Course: SECB3203
- Assessment: Lab 11
- Student name: SARVESWARI A/P VASUTHEVAN
- Matric no: A24CS0185
- Group ID: 
- AI level: 1
- Tools cited: - Tools cited: Google (2026). Gemini. Retrieved 30 December 2026 from https://gemini.google.com

## Declaration (tick exactly one)

- [ ] NIL RETURN: I did not use any generative AI tool for this assessment.
- [/] I used AI. Every interaction that influenced my work is logged below. The log is true and complete.

## Entry 1

- Date: 2026-12-30 22:38 +08:00
- Tool: Google (2026). Gemini. Retrieved 30 December 2026 from https://gemini.google.com
- Purpose: explain
- Prompt: guide me through this lab
- Output: Provided a file-by-file walkthrough for Lab 11 (`src/bio_tools.py`, `tests/test_lab11_agreement.py`, and Q&A notes) covering Biopython parsing, translation, alignment, ORF detection, and FASTQ filtering.
- Verified by: Ran `python -m pytest` and `ruff check src`, checked `data/amplicons.fasta` and `data/reads.fastq`, and cross-checked against Biopython docs.
- My change: Kept `src/sequence_utils.py` agreement tests without pulling in `lookup.py`, reviewed every function line-by-line, and adjusted edge cases so I could explain them in the Q&A.
- Used in: `src/bio_tools.py`, `tests/test_lab11_agreement.py`, `AI_USE_LOG.md`

<!-- Copy the whole 'Entry' block for each extra interaction: ## Entry 2, ## Entry 3 ... -->
