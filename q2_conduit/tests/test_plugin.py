import pandas
from pandas.testing import assert_frame_equal
from qiime2.plugin.testing import TestPluginBase
from q2_conduit import PACKAGE_NAME
from q2_conduit._plugin import extract, SAMPLE_ID_KEY, FEATURE_KEY
from q2_conduit.tests.test_transformers import (
    TestConduitIntensityTableFormatTransformers,
    TestConduitTaxonomyFormatTransformers)


class TestExtractConduitData(TestPluginBase):
    package = f'{PACKAGE_NAME}.tests'

    def test_extract(self):
        """Test the extract function to ensure it transforms data correctly."""

        human_tax_str = ('k__Metazoa; p__Chordata; c__Mammalia; o__Primates; '
                         'f__Hominidae; g__Homo; s__Homo sapiens')
        bact_tax_str = ('k__Pseudomonadati; p__Bacteroidota; c__Bacteroidia; '
                        'o__Bacteroidales; f__Bacteroidaceae; g__Bacteroides; '
                        's__Bacteroides thetaiotaomicron')
        expected_taxonomy_dict = {
            'Taxon': {
                'A0A024R1R8': human_tax_str,
                'Q9Y2S6': human_tax_str,
                'A0A075B6R9': human_tax_str,
                'A0A075B6S2': human_tax_str,
                'A0A0A0MRZ7': human_tax_str,
                'A2NJV5': human_tax_str,
                'A0A075B7D0': human_tax_str,
                'A0A0B4J1X5': human_tax_str,
                'A0A0C4DH42': human_tax_str,
                'P01764': human_tax_str,
                'P01767': human_tax_str,
                'P01768': human_tax_str,
                'P01772': human_tax_str,
                'P0DP02': human_tax_str,
                'P0DP03': human_tax_str,
                'A0A0C4DH25': human_tax_str,
                'P01619': human_tax_str,
                'A0A0C4DH31': human_tax_str,
                'P23083': human_tax_str,
                'A0A0N7I9E4': bact_tax_str,
                'A0A0P0ELD6': bact_tax_str,
                'A0A0P0ELK7': bact_tax_str,
                'A0A0P0EY72': bact_tax_str,
                'A0A2N8I2H0': "k__Pseudomonadati; p__Verrucomicrobiota; "
                              "c__Verrucomicrobiia; o__Verrucomicrobiales; "
                              "f__Akkermansiaceae; g__Akkermansia; "
                              "s__Akkermansia muciniphila",
                'A0A174VQ70': bact_tax_str,
                'C6ISE9': bact_tax_str,
                'A0A174VUJ9': bact_tax_str,
                'A0A174VUP5': bact_tax_str,
                'A0A174W0C1': bact_tax_str,
                'O60814': human_tax_str,
                'P58876': human_tax_str,
                'P62807': human_tax_str,
                'Q5QNW6': human_tax_str,
                'Q93079': human_tax_str,
                'Q99877': human_tax_str,
                'Q99879': human_tax_str,
                'Q99880': human_tax_str}
        }
        expected_taxonomy_df = pandas.DataFrame(expected_taxonomy_dict)
        expected_taxonomy_df.index.name = FEATURE_KEY

        expected_intensities_dict = {
            'A0A075B6R9': {'example1': 4651.62, 'example2': 0},
            'A0A075B7D0': {'example1': 44183.9, 'example2': 329765.0},
            'A0A0N7I9E4': {'example1': 0, 'example2': 1223980.0},
            'A0A0P0ELD6': {'example1': 7289.61, 'example2': 2247030.0},
            'A0A0P0ELK7': {'example1': 0, 'example2': 604780.0},
            'A0A174VUJ9': {'example1': 0, 'example2': 130829.0}}

        expected_intensities_df = pandas.DataFrame(expected_intensities_dict)
        expected_intensities_df.index.name = SAMPLE_ID_KEY

        input_intensities_df = pandas.DataFrame(
            TestConduitIntensityTableFormatTransformers.expected_dict)
        input_taxonomy_df = pandas.DataFrame(
            TestConduitTaxonomyFormatTransformers.expected_dict)

        obs_feature_table_df, obs_taxonomy_df = extract(
            input_intensities_df, input_taxonomy_df)

        assert_frame_equal(obs_feature_table_df, expected_intensities_df)
        assert_frame_equal(obs_taxonomy_df, expected_taxonomy_df)
