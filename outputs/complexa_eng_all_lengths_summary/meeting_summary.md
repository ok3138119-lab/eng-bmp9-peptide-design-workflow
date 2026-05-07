# ENG-BMP9 Bioactive Hotspot Peptide Binder Design Summary

## Workflow

5HZW structure → ENG chain extraction → bioactive hotspot definition → Proteina-Complexa binder generation → AF2 reward-based screening.

## Candidate generation

- L30: 5 candidates
- L40: 5 candidates
- L50: 5 candidates
- Total: 15 candidates

## Top 5 candidates

|   overall_rank | length_group   | candidate_id      |   binder_length | binder_sequence                                    |   total_reward |   af2folding_i_pae |   af2folding_plddt |   af2folding_i_ptm_log |   af2folding_pae |   af2folding_rmsd | pdb_file                                                                                                                         |
|---------------:|:---------------|:------------------|----------------:|:---------------------------------------------------|---------------:|-------------------:|-------------------:|-----------------------:|-----------------:|------------------:|:---------------------------------------------------------------------------------------------------------------------------------|
|              1 | L40            | L40_candidate_003 |              40 | SAKQEFLEYNRLIQEYAANGNLDLAAEARDKAAEIAEKLG           |      -0.369107 |           0.369107 |           0.168529 |               0.733214 |         0.335062 |           2.34701 | /root/autodl-tmp/workspaces/peptide-design-pipeline/outputs/complexa_eng_L40_N5_nsteps400/pdbs/job_0_n_341_id_2_single_orig0.pdb |
|              2 | L40            | L40_candidate_004 |              40 | NEQTVNDLKEAANEAEAKGEVEYAKTFRMNADNYKTRLSE           |      -0.38692  |           0.38692  |           0.208296 |               0.695616 |         0.352394 |           1.77694 | /root/autodl-tmp/workspaces/peptide-design-pipeline/outputs/complexa_eng_L40_N5_nsteps400/pdbs/job_0_n_341_id_3_single_orig0.pdb |
|              3 | L50            | L50_candidate_004 |              50 | MVECPLPDLSQFSSSEELAAFFNDLAVLCQKPGVYFSPTLSLEQQFKVAQ |      -0.407753 |           0.407753 |           0.235004 |               0.739915 |         0.372103 |           1.72978 | /root/autodl-tmp/workspaces/peptide-design-pipeline/outputs/complexa_eng_L50_N5_nsteps400/pdbs/job_0_n_351_id_3_single_orig0.pdb |
|              4 | L50            | L50_candidate_001 |              50 | MEKELFLQANELIAAGKYEEALKFANENNLEQARANAEYLLALKGKEVVP |      -0.492337 |           0.492337 |           0.274689 |               0.558219 |         0.44212  |           2.18853 | /root/autodl-tmp/workspaces/peptide-design-pipeline/outputs/complexa_eng_L50_N5_nsteps400/pdbs/job_0_n_351_id_0_single_orig0.pdb |
|              5 | L50            | L50_candidate_002 |              50 | MYIQEAKNLMKQENCPANQSGLCAAKVAQEVANKYQLSKVNTNKISKALT |      -0.548351 |           0.548351 |           0.27831  |               0.473038 |         0.485018 |           1.94626 | /root/autodl-tmp/workspaces/peptide-design-pipeline/outputs/complexa_eng_L50_N5_nsteps400/pdbs/job_0_n_351_id_1_single_orig0.pdb |

## Note

These are computational first-round candidates. They should be further checked by structural visualization, interface contact analysis, and additional validation before any experimental conclusion.
