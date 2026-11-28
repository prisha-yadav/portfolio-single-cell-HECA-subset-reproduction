"""Check replication-screen behavior on deliberately confounded capture metadata."""
import pandas as pd
from scripts.stromal_donor_support import screen_support


def main():
    rows = []
    # Three donors per arm, two captures each: six captures are still three donors.
    for stage, prefix in [('Secretory Early', 'A'), ('Secretory Mid', 'B')]:
        for donor in range(3):
            for capture in range(2):
                for cell in range(20):
                    rows.append(dict(dataset='study1', donor=f'{prefix}{donor}',
                        sample=f'{prefix}{donor}_{capture}', Stage=stage, Group='Ctrl_Superficial',
                        Biopsy_type='Superficial_Eutopic', exposure_status='unknown',
                        state='eStromal', annotation_discordant=cell == 0, library=f'lib{capture}'))
    obs = pd.DataFrame(rows)
    tables, _ = screen_support(obs, 'state', thresholds=(20,))
    result = tables['contrast_support']
    primary = result.loc[result.contrast.eq('early_vs_mid_secretory')
                         & result.state.eq('eStromal')
                         & result.uncertainty.eq('retain_discordant')].iloc[0]
    assert primary.n_donors_A == primary.n_donors_B == 3
    assert primary.n_captures_A == primary.n_captures_B == 6
    assert primary.screening_status == 'replicated_in_shared_stratum_review_design'
    sensitivity = result.loc[result.contrast.eq('early_vs_mid_secretory')
                             & result.state.eq('eStromal')
                             & result.uncertainty.eq('exclude_discordant')].iloc[0]
    assert sensitivity.n_donors_A == sensitivity.n_donors_B == 0
    # Move the second arm to another study: global counts remain, within-study overlap disappears.
    obs.loc[obs.Stage.eq('Secretory Mid'), 'dataset'] = 'study2'
    tables, _ = screen_support(obs, 'state', thresholds=(20,))
    primary = tables['contrast_support'].query(
        "contrast == 'early_vs_mid_secretory' and state == 'eStromal' and uncertainty == 'retain_discordant'").iloc[0]
    assert primary.n_donors_A == primary.n_donors_B == 3
    assert primary.best_shared_stratum_min_donors == 0
    assert primary.screening_status == 'replicated_overall_review_confounding'
    print('Passed: captures do not inflate donors; cell thresholds and discordance sensitivity; '
          'study confounding is distinguished from overall replication.')


if __name__ == '__main__':
    main()
