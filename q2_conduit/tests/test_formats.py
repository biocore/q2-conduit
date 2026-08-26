import warnings

from q2_conduit import (
    PACKAGE_NAME, ConduitIntensityFormat, ConduitCountFormat,
    ConduitTaxonomyFormat)
from qiime2.plugin import ValidationError
from qiime2.plugin.testing import TestPluginBase

DEPRECATION_MSG_REGEX = r'ConduitCountTable is deprecated'


class TestConduitIntensityTableFormat(TestPluginBase):
    package = f'{PACKAGE_NAME}.tests'

    def test_conduitintensitytable_format_valid(self):
        filenames = ['protein_group_matrix_short.tsv']
        filepaths = [self.get_data_path(filename)
                     for filename in filenames]

        for filepath in filepaths:
            test_format = ConduitIntensityFormat(filepath, mode='r')
            test_format.validate()

    def test_conduitintensitytable_format_invalid(self):
        filenames = ['protein_group_matrix_empty.tsv',
                     'protein_group_matrix_short_missing_col.tsv',
                     'protein_group_matrix_short_no_samples.tsv']
        filepaths = [self.get_data_path(filename)
                     for filename in filenames]

        for filepath in filepaths:
            with self.assertRaisesRegex(ValidationError, r'Expected '):
                test_format = ConduitIntensityFormat(filepath, mode='r')
                test_format.validate()


# same-pattern-ok: one format test class per format kept explicit
class TestConduitCountTableFormat(TestPluginBase):
    """Covers the deprecated format retained for pre-rename artifacts."""

    package = f'{PACKAGE_NAME}.tests'

    def test_conduitcounttable_format_valid(self):
        filenames = ['protein_group_matrix_short.tsv']
        filepaths = [self.get_data_path(filename)
                     for filename in filenames]

        for filepath in filepaths:
            test_format = ConduitCountFormat(filepath, mode='r')
            with self.assertWarnsRegex(FutureWarning, DEPRECATION_MSG_REGEX):
                test_format.validate()

    def test_conduitcounttable_format_valid_quiet_below_max(self):
        filepath = self.get_data_path('protein_group_matrix_short.tsv')

        # 'min' is the level routine use of an existing artifact triggers,
        # so nothing should be said to someone merely reading old data
        test_format = ConduitCountFormat(filepath, mode='r')
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            test_format.validate(level='min')

        observed = [str(w.message) for w in caught
                    if issubclass(w.category, FutureWarning)]
        self.assertEqual([], observed)

    def test_conduitcounttable_format_invalid(self):
        filenames = ['protein_group_matrix_empty.tsv',
                     'protein_group_matrix_short_missing_col.tsv',
                     'protein_group_matrix_short_no_samples.tsv']
        filepaths = [self.get_data_path(filename)
                     for filename in filenames]

        for filepath in filepaths:
            with self.assertRaisesRegex(ValidationError, r'Expected '):
                test_format = ConduitCountFormat(filepath, mode='r')
                test_format.validate()


# same-pattern-ok: one format test class per format kept explicit
class TestConduitTaxonomyFormat(TestPluginBase):
    package = f'{PACKAGE_NAME}.tests'

    def test_conduittaxonomy_format_valid(self):
        filenames = ['database_taxonomy_short.tsv']
        filepaths = [self.get_data_path(filename)
                     for filename in filenames]

        for filepath in filepaths:
            test_format = ConduitTaxonomyFormat(filepath, mode='r')
            test_format.validate()

    def test_conduittaxonomy_format_invalid(self):
        filenames = [
            # empty data section
            'database_taxonomy_empty.tsv',
            # missing column "family"
            'database_taxonomy_short_missing_col.tsv'
        ]
        filepaths = [self.get_data_path(filename)
                     for filename in filenames]

        for filepath in filepaths:
            with self.assertRaisesRegex(ValidationError, r'Expected '):
                test_format = ConduitTaxonomyFormat(filepath, mode='r')
                test_format.validate()
