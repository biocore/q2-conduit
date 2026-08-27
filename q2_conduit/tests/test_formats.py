from q2_conduit import (
    PACKAGE_NAME, ConduitIntensityFormat, ConduitTaxonomyFormat)
from qiime2.plugin import ValidationError
from qiime2.plugin.testing import TestPluginBase

# Pair each invalid file with a fragment of the message it must produce so a
# test can't pass on the strength of some unrelated validation failure.
INVALID_INTENSITY_FNAMES_TO_MSGS = {
    'protein_group_matrix_empty.tsv':
        'Expected at least one row',
    'protein_group_matrix_short_missing_col.tsv':
        "Expected column 'protein_group' to be present",
    'protein_group_matrix_short_no_samples.tsv':
        'Expected at least 2 columns',
    'protein_group_matrix_short_nonnumeric.tsv':
        'Expected only numeric intensity columns',
}

INVALID_TAXONOMY_FNAMES_TO_MSGS = {
    'protein_group_taxonomy_empty.tsv':
        'Expected at least one row',
    'protein_group_taxonomy_short_missing_col.tsv':
        "Expected column 'family' to be present",
}


class TestConduitIntensityTableFormat(TestPluginBase):
    package = f'{PACKAGE_NAME}.tests'

    def test_conduitintensitytable_format_valid(self):
        filepath = self.get_data_path('protein_group_matrix_short.tsv')

        test_format = ConduitIntensityFormat(filepath, mode='r')
        test_format.validate()

    def test_conduitintensitytable_format_invalid(self):
        for filename, msg in INVALID_INTENSITY_FNAMES_TO_MSGS.items():
            with self.subTest(filename=filename):
                filepath = self.get_data_path(filename)

                with self.assertRaisesRegex(ValidationError, msg):
                    test_format = ConduitIntensityFormat(filepath, mode='r')
                    test_format.validate()

    def test_conduitintensitytable_format_invalid_taxonomy_file(self):
        """Both Conduit files key on protein_group, so they look alike."""

        filepath = self.get_data_path('protein_group_taxonomy_short.tsv')

        test_format = ConduitIntensityFormat(filepath, mode='r')
        with self.assertRaisesRegex(
                ValidationError, 'Expected only numeric intensity columns'):
            test_format.validate()


# same-pattern-ok: one format test class per format kept explicit
class TestConduitTaxonomyFormat(TestPluginBase):
    package = f'{PACKAGE_NAME}.tests'

    def test_conduittaxonomy_format_valid(self):
        filepath = self.get_data_path('protein_group_taxonomy_short.tsv')

        test_format = ConduitTaxonomyFormat(filepath, mode='r')
        test_format.validate()

    def test_conduittaxonomy_format_invalid(self):
        for filename, msg in INVALID_TAXONOMY_FNAMES_TO_MSGS.items():
            with self.subTest(filename=filename):
                filepath = self.get_data_path(filename)

                with self.assertRaisesRegex(ValidationError, msg):
                    test_format = ConduitTaxonomyFormat(filepath, mode='r')
                    test_format.validate()
