import pandas
from pandas.testing import assert_frame_equal
from qiime2.plugin.testing import TestPluginBase
from q2_conduit import PACKAGE_NAME
from q2_conduit._plugin import (
    extract, _generate_taxonomy_str, SAMPLE_ID_KEY, FEATURE_KEY, TAXON_KEY,
    UNASSIGNED_TAXON)

PARABACTEROIDES_TAX_STR = (
    'k__Pseudomonadati; p__Bacteroidota; c__Bacteroidia; o__Bacteroidales; '
    'f__Tannerellaceae; g__Parabacteroides; s__Parabacteroides goldsteinii')
MUS_TAX_STR = ('k__Metazoa; p__Chordata; c__Mammalia; o__Rodentia; '
               'f__Muridae; g__Mus; s__Mus musculus')
# genus is empty but species is assigned, so the empty rank is held open
LACHNO_SPECIES_TAX_STR = (
    'k__Bacillati; p__Bacillota; c__Clostridia; o__Lachnospirales; '
    'f__Lachnospiraceae; g__; s__Lachnospiraceae bacterium A4')
LACHNO_FAMILY_TAX_STR = (
    'k__Bacillati; p__Bacillota; c__Clostridia; o__Lachnospirales; '
    'f__Lachnospiraceae; g__; s__')
OSCILLO_FAMILY_TAX_STR = (
    'k__Bacillati; p__Bacillota; c__Clostridia; o__Eubacteriales; '
    'f__Oscillospiraceae; g__; s__')


class TestExtractConduitData(TestPluginBase):
    package = f'{PACKAGE_NAME}.tests'

    def _read_data(self, filename):
        result = pandas.read_csv(
            self.get_data_path(filename), sep='\t', header=0)
        return result

    def test_extract(self):
        """Test the extract function to ensure it transforms data correctly."""

        expected_taxonomy_dict = {
            TAXON_KEY: {
                'A0A0J6F747': PARABACTEROIDES_TAX_STR,
                'A0A5F8MQB6;G3X8Z1': MUS_TAX_STR,
                'UPI000338C22A': LACHNO_SPECIES_TAX_STR,
                'UPI00033B380B;UPI00033BB9B4': LACHNO_SPECIES_TAX_STR,
                'A0A939BDP3': OSCILLO_FAMILY_TAX_STR,
                'A0AC61R2K3;UPI000EA39E31': LACHNO_FAMILY_TAX_STR,
                'A0AAD3UM67': UNASSIGNED_TAXON,
                'A0AC61R0J8;UPI000EA26B0F': UNASSIGNED_TAXON,
                'UPI0003394366': UNASSIGNED_TAXON}
        }
        expected_taxonomy_df = pandas.DataFrame(expected_taxonomy_dict)
        expected_taxonomy_df.index.name = FEATURE_KEY

        # every protein group survives, multi-protein ones included, and
        # unmeasured (NA) intensities land as zeroes
        expected_intensities_dict = {
            'A0A0J6F747': {'CB020_P3_E3': 240250.765625, 'CB020_P3_C3': 0.0},
            'A0A5F8MQB6;G3X8Z1': {
                'CB020_P3_E3': 7763117.0, 'CB020_P3_C3': 37413716.0},
            'UPI000338C22A': {'CB020_P3_E3': 0.0, 'CB020_P3_C3': 0.0},
            'UPI00033B380B;UPI00033BB9B4': {
                'CB020_P3_E3': 590029.125, 'CB020_P3_C3': 0.0},
            'A0A939BDP3': {'CB020_P3_E3': 0.0, 'CB020_P3_C3': 0.0},
            'A0AC61R2K3;UPI000EA39E31': {
                'CB020_P3_E3': 56831.76171875, 'CB020_P3_C3': 113142.0390625},
            'A0AAD3UM67': {'CB020_P3_E3': 0.0, 'CB020_P3_C3': 0.0},
            'A0AC61R0J8;UPI000EA26B0F': {
                'CB020_P3_E3': 1506811.5, 'CB020_P3_C3': 0.0},
            'UPI0003394366': {
                'CB020_P3_E3': 177913.734375, 'CB020_P3_C3': 0.0}}
        expected_intensities_df = pandas.DataFrame(expected_intensities_dict)
        expected_intensities_df.index.name = SAMPLE_ID_KEY

        input_intensities_df = self._read_data(
            'protein_group_matrix_short.tsv')
        input_taxonomy_df = self._read_data(
            'protein_group_taxonomy_short.tsv')

        obs_feature_table_df, obs_taxonomy_df = extract(
            input_intensities_df, input_taxonomy_df)

        assert_frame_equal(obs_feature_table_df, expected_intensities_df)
        assert_frame_equal(obs_taxonomy_df, expected_taxonomy_df)


class TestGenerateTaxonomyStr(TestPluginBase):
    package = f'{PACKAGE_NAME}.tests'

    def test__generate_taxonomy_str(self):
        row = pandas.Series({
            'domain': 'Bacteria', 'kingdom': 'Pseudomonadati',
            'phylum': 'Bacteroidota', 'class': 'Bacteroidia',
            'order': 'Bacteroidales', 'family': 'Tannerellaceae',
            'genus': 'Parabacteroides',
            'species': 'Parabacteroides goldsteinii'})

        obs = _generate_taxonomy_str(row)

        self.assertEqual(PARABACTEROIDES_TAX_STR, obs)

    def test__generate_taxonomy_str_internal_gap(self):
        row = pandas.Series({
            'domain': 'Bacteria', 'kingdom': 'Bacillati',
            'phylum': 'Bacillota', 'class': 'Clostridia',
            'order': 'Lachnospirales', 'family': 'Lachnospiraceae',
            'genus': None, 'species': 'Lachnospiraceae bacterium A4'})

        obs = _generate_taxonomy_str(row)

        self.assertEqual(LACHNO_SPECIES_TAX_STR, obs)

    def test__generate_taxonomy_str_unassigned(self):
        """A group with nothing at or below kingdom gets the single label."""

        # domain is populated, but it is not a rank this plugin reports
        row = pandas.Series({
            'domain': 'Bacteria', 'kingdom': None, 'phylum': None,
            'class': None, 'order': None, 'family': None, 'genus': None,
            'species': None})

        obs = _generate_taxonomy_str(row)

        self.assertEqual(UNASSIGNED_TAXON, obs)
