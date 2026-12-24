# Text-to-Scent Perception Dataset

Data for the paper *Can You Smell the Story? Perceived Correspondence Between Text Prompts and Computationally Generated Scents* (under review).

100 perfumes were generated from four-dimensional Korean text prompts (Persona, Material, Temporal context, Place) and physically manufactured. Each was evaluated by 10 participants (104 participants, 1,000 evaluations). For each perfume, participants wrote a free-text impression, rated 16 keywords on a 0–10 similarity scale (the 4 input keywords and 12 distractors), and rated their preference on a 0–5 scale. All text is in Korean.

The study was approved by the Myongji University IRB (MJU 2026-03-002).

## Files

| File | One row is |
|---|---|
| `data/perfumes.csv` | a perfume: input keywords and recipe structure flag |
| `data/recipe_notes.csv` | a note in a recipe: note, position (TOP/MIDDLE/BASE), weight |
| `data/keywords.csv` | a keyword shown for a perfume, with its role (input / far_distractor / random_distractor) |
| `data/participants.csv` | a participant: age group, gender, fragrance usage frequency (1–5) |
| `data/responses.csv` | an evaluation: preference, free text, presentation order (`trial_index`) |
| `data/ratings.csv` | a keyword similarity rating (0–10) |

Tables join on `perfume_id`, `participant_id`, and `response_id`. CSV files are UTF-8 with BOM (`encoding="utf-8-sig"`).

## License

CC BY 4.0

## Contact

Jooyoung Kim, Myongji University (harrykim@mju.ac.kr)
