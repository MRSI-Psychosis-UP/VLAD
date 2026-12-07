"""Missing-value and selected-population regression-type defaults."""
from pathlib import Path
import tempfile
import unittest

import numpy as np
import pandas as pd
from streamlit.testing.v1 import AppTest

from vlad.gui.design import filter_rows, missing_covariate_values
from vlad.gui.wizard import _default_model_type
from vlad.workflow.core import build_model, read_covariates


class CovariateTypeInferenceTests(unittest.TestCase):
    def test_text_missing_markers_are_case_insensitive(self):
        values = pd.Series([None, np.nan, '', '  ', 'nan', 'NaN', 'NAN',
                            'na', 'NA', 'n/a', 'N/A', ' N/a ', '21', 'CTRL', 0])
        self.assertEqual(missing_covariate_values(values).tolist(), [True] * 12 + [False] * 3)
        self.assertEqual(_default_model_type(pd.Series(['21', '27', '35', 'NaN', 'N/A'])), 'Numeric')

    def test_read_table_has_value_filter_excludes_case_variant_missing_markers(self):
        with tempfile.TemporaryDirectory(prefix='vlad-missing-type-') as directory:
            table = Path(directory) / 'covars.tsv'
            pd.DataFrame({'participant_id': [f'{i:03d}' for i in range(7)],
                          'session_id': ['01'] * 7,
                          'Age': ['20', 'NaN', '30', 'N/A', 'Na', 'nan', '25']}).to_csv(table, sep='\t', index=False)
            frame, _, subject, session = read_covariates(table)
            selected = filter_rows(frame, subject, session,
                                   filters=[{'column': 'Age', 'operator': 'not missing'}])
        self.assertEqual(selected['frame'].participant_id.tolist(), ['000', '002', '006'])
        self.assertEqual(selected['frame'].Age.tolist(), ['20', '30', '25'])
        self.assertEqual(len(selected['dropped_rows']), 4)

    def test_required_missing_age_is_rejected_for_numeric_and_categorical_roles(self):
        frame = pd.DataFrame({'participant_id': [f'{i:03d}' for i in range(6)],
                              'session_id': ['01'] * 6,
                              'Age': ['20', '21', 'NaN', '22', '23', '24']})
        for kind in ['Numeric', 'Categorical']:
            with self.subTest(kind=kind):
                roles = [{'Name': 'Age', 'Type': kind, 'Include': True,
                          'Confound': False, 'Regressor': True, 'Reference': ''}]
                with self.assertRaisesRegex(ValueError, r'Age is missing.*002_01'):
                    build_model(frame, roles)

    def model_app(self, *, categorical_age=False):
        # An excluded nonnumeric row must not determine the selected population's
        # default predictor type. The final eight observations all have numeric age.
        data = {'participant_id': [f'{i:03d}' for i in range(9)],
                'session_id': ['01'] * 9,
                'Age': ['unavailable', '21', '27', '28', '39', '24', '35', '48', '40'],
                'Sex': ['F', 'F', 'M', 'F', 'M', 'F', 'M', 'F', 'M']}
        explicit = ([{'Name': 'Age', 'Type': 'Categorical', 'Include': True,
                      'Confound': False, 'Regressor': True, 'Reference': '', 'Z-score': False},
                     {'Name': 'Sex', 'Type': 'Categorical', 'Include': False,
                      'Confound': False, 'Regressor': False, 'Reference': '', 'Z-score': False}]
                    if categorical_age else None)
        code = f'''import pandas as pd
import streamlit as st
from vlad.gui.wizard import model_page
if 'workflow' not in st.session_state:
    state = {{'frame': pd.DataFrame({data!r}), 'subject': 'participant_id',
              'session': 'session_id', 'excluded': [0], 'table_id': 'type-inference-test'}}
    explicit = {explicit!r}
    if explicit is not None:
        state['roles'] = explicit
    st.session_state['workflow'] = state
model_page(st.session_state['workflow'])
'''
        return AppTest.from_string(code, default_timeout=15).run()

    def test_model_defaults_use_included_rows(self):
        app = self.model_app()
        self.assertFalse(app.exception, str(app.exception))
        roles = {row['Name']: row for row in app.session_state['workflow']['roles']}
        self.assertEqual(roles['Age']['Type'], 'Numeric')
        self.assertEqual(roles['Sex']['Type'], 'Categorical')
        self.assertTrue(any('8 observations' in item.value and '2 model columns' in item.value
                            for item in app.success))

    def test_explicit_existing_categorical_role_is_preserved(self):
        app = self.model_app(categorical_age=True)
        self.assertFalse(app.exception, str(app.exception))
        roles = {row['Name']: row for row in app.session_state['workflow']['roles']}
        self.assertEqual(roles['Age']['Type'], 'Categorical')


if __name__ == '__main__':
    unittest.main()
