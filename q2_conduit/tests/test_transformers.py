import numpy as np
import pandas
from pandas.testing import assert_frame_equal
from qiime2.plugin.testing import TestPluginBase
from q2_conduit import (
    PACKAGE_NAME, ConduitIntensityFormat, ConduitCountFormat,
    ConduitTaxonomyFormat)
from q2_conduit._formats_and_types import (
    PROTEIN_ID_KEY, KINGDOM_KEY, PHYLUM_KEY, CLASS_KEY, ORDER_KEY,
    SPECIES_KEY, GENUS_KEY, FAMILY_KEY,
    PROTEIN_GROUP_KEY, PROTEIN_NAMES_KEY, GENES_KEY,
    FIRST_PROTEIN_DESCRIPTION_KEY, NUM_SEQUENCES_KEY,
    NUM_PROTEOTYPIC_SEQUENCES_KEY)


class TestConduitIntensityTableFormatTransformers(TestPluginBase):
    package = f'{PACKAGE_NAME}.tests'

    expected_dict = {
        PROTEIN_GROUP_KEY: [
            'A0A024R1R8;Q9Y2S6', 'A0A075B6R9',
            'A0A075B6S2;A0A0A0MRZ7;A2NJV5', 'A0A075B7D0',
            'A0A0B4J1X5;A0A0C4DH42;P01764;P01767;P01768;P01772;P0DP02;P0DP03',
            'A0A0C4DH25;P01619',
            'A0A0C4DH31;P23083', 'A0A0N7I9E4', 'A0A0P0ELD6', 'A0A0P0ELK7',
            'A0A0P0EY72;A0A2N8I2H0',
            'A0A174VQ70;C6ISE9', 'A0A174VUJ9', 'A0A174VUP5;A0A174W0C1',
            'O60814;P58876;P62807;Q5QNW6;Q93079;Q99877;Q99879;Q99880'],
        PROTEIN_NAMES_KEY: [
            'TMA7B_HUMAN;TMA7_HUMAN', 'KVD24_HUMAN',
            'KV229_HUMAN;KVD26_HUMAN;KVD29_HUMAN',
            'A0A075B7D0_HUMAN',
            'HV323_HUMAN;HV330_HUMAN;HV333_HUMAN;HV353_HUMAN;HV366_HUMAN;HV3'
            '74_HUMAN;HVC05_HUMAN;HVC33_HUMAN',
            'KV320_HUMAN;KVD20_HUMAN', 'HV102_HUMAN;HV118_HUMAN',
            'A0A0N7I9E4_BACT4', 'A0A0P0ELD6_BACT4', 'A0A0P0ELK7_BACT4',
            'A0A0P0EY72_BACT4;A0A2N8I2H0_9BACT',
            'A0A174VQ70_BACT4;C6ISE9_BACT4', 'A0A174VUJ9_BACT4',
            'A0A174VUP5_BACT4;A0A174W0C1_BACT4',
            'H2B1C_HUMAN;H2B1D_HUMAN;H2B1H_HUMAN;H2B1K_HUMAN;H2B1L_HUMAN;H2B'
            '1M_HUMAN;H2B1N_HUMAN;H2B2F_HUMAN'],
        GENES_KEY: [
            'TMA7;TMA7B', 'IGKV2D-24', 'IGKV2-29;IGKV2D-26;IGKV2D-29',
            'IGHV1OR15-1',
            'IGHV3-23;IGHV3-30;IGHV3-30-3;IGHV3-30-5;IGHV3-33;IGHV3-53;IGHV'
            '3-66;IGHV3-74',
            'IGKV3-20;IGKV3D-20', 'IGHV1-18;IGHV1-2', 'ahpC', 'pckA',
            'rplC', 'prfA', 'ERS852557_03644;ERS852557_03883',
            'lysC_2', 'rpfC_5;rpfC_6',
            'H2BC12;H2BC13;H2BC14;H2BC15;H2BC18;H2BC4;H2BC5;H2BC9'],
        FIRST_PROTEIN_DESCRIPTION_KEY: [
            'Translation machinery-associated protein 7B',
            'Probable non-functional immunoglobulin kappa variable 2D-24',
            'Immunoglobulin kappa variable 2D-29',
            'Immunoglobulin heavy variable 1/OR15-1 (non-functional) (Fra'
            'gment)',
            'Immunoglobulin heavy variable 3-74',
            'Immunoglobulin kappa variable 3D-20',
            'Immunoglobulin heavy variable 1-18',
            'Alkyl hydroperoxide reductase C',
            'Phosphoenolpyruvate carboxykinase (ATP)',
            'Large ribosomal subunit protein uL3',
            'Peptide chain release factor 1',
            'Outer membrane receptor proteins, mostly Fe transport',
            'Aspartokinase', 'histidine kinase', 'Histone H2B type 1-K'],
        NUM_SEQUENCES_KEY: [1, 1, 3, 1, 1, 1, 1, 2, 12, 3, 1, 1, 2, 1, 4],
        NUM_PROTEOTYPIC_SEQUENCES_KEY: [
            0, 1, 0, 1, 0, 0, 0, 2, 12, 3, 1, 0, 2, 0, 0],
        'example1': [
            94418.8, 4651.62, 558604.0, 44183.9, 75618200.0, 2589.69,
            457813.0, np.nan, 7289.61, np.nan, np.nan,
            2707.42, np.nan, np.nan, 310739.0],
        'example2': [
            np.nan, np.nan, 200393.0, 329765.0, np.nan, np.nan, np.nan,
            1223980.0, 2247030.0, 604780.0, 1213390.0,
            426548.0, 130829.0, 9251.36, 580894.0]}

    def test_conduitintensitytableformat_to_dataframe(self):
        input_fname = "protein_group_matrix_short.tsv"

        expected_df = pandas.DataFrame(self.expected_dict)

        _, obs_df = self.transform_format(
            ConduitIntensityFormat, pandas.DataFrame,
            filename=input_fname)

        assert_frame_equal(obs_df, expected_df)


# same-pattern-ok: one transformer test class per format kept explicit
class TestConduitCountTableFormatTransformers(TestPluginBase):
    """Covers the deprecated format retained for pre-rename artifacts."""

    package = f'{PACKAGE_NAME}.tests'

    def test_conduitcounttableformat_to_dataframe(self):
        input_fname = "protein_group_matrix_short.tsv"

        # the deprecated format reads the same file, so it must yield the
        # same frame as its replacement
        expected_df = pandas.DataFrame(
            TestConduitIntensityTableFormatTransformers.expected_dict)

        _, obs_df = self.transform_format(
            ConduitCountFormat, pandas.DataFrame,
            filename=input_fname)

        assert_frame_equal(obs_df, expected_df)


# same-pattern-ok: one transformer test class per format kept explicit
class TestConduitTaxonomyFormatTransformers(TestPluginBase):
    package = f'{PACKAGE_NAME}.tests'

    expected_dict = {
        PROTEIN_ID_KEY: [
            'A0A024R1R8', 'Q9Y2S6', 'A0A075B6R9', 'A0A075B6S2',
            'A0A0A0MRZ7', 'A2NJV5', 'A0A075B7D0', 'A0A0B4J1X5',
            'A0A0C4DH42', 'P01764', 'P01767', 'P01768', 'P01772', 'P0DP02',
            'P0DP03', 'A0A0C4DH25', 'P01619', 'A0A0C4DH31', 'P23083',
            'A0A0N7I9E4', 'A0A0P0ELD6', 'A0A0P0ELK7', 'A0A0P0EY72',
            'A0A2N8I2H0', 'A0A174VQ70', 'C6ISE9', 'A0A174VUJ9',
            'A0A174VUP5', 'A0A174W0C1', 'O60814', 'P58876', 'P62807',
            'Q5QNW6', 'Q93079', 'Q99877', 'Q99879', 'Q99880'],
        'organism_type': [
            'host', 'host', 'host', 'host', 'host', 'host', 'host', 'host',
            'host', 'host', 'host', 'host', 'host', 'host', 'host', 'host',
            'host', 'host', 'host', 'microbiome', 'microbiome',
            'microbiome', 'microbiome', 'microbiome', 'microbiome',
            'microbiome', 'microbiome', 'microbiome', 'microbiome', 'host',
            'host', 'host', 'host', 'host', 'host', 'host', 'host'],
        'domain': [
            'Eukaryota', 'Eukaryota', 'Eukaryota', 'Eukaryota',
            'Eukaryota', 'Eukaryota', 'Eukaryota', 'Eukaryota',
            'Eukaryota', 'Eukaryota', 'Eukaryota', 'Eukaryota',
            'Eukaryota', 'Eukaryota', 'Eukaryota', 'Eukaryota',
            'Eukaryota', 'Eukaryota', 'Eukaryota', 'Bacteria', 'Bacteria',
            'Bacteria', 'Bacteria', 'Bacteria', 'Bacteria', 'Bacteria',
            'Bacteria', 'Bacteria', 'Bacteria', 'Eukaryota', 'Eukaryota',
            'Eukaryota', 'Eukaryota', 'Eukaryota', 'Eukaryota',
            'Eukaryota', 'Eukaryota'],
        KINGDOM_KEY: [
            'Metazoa', 'Metazoa', 'Metazoa', 'Metazoa', 'Metazoa',
            'Metazoa', 'Metazoa', 'Metazoa', 'Metazoa', 'Metazoa',
            'Metazoa', 'Metazoa', 'Metazoa', 'Metazoa', 'Metazoa',
            'Metazoa', 'Metazoa', 'Metazoa', 'Metazoa', 'Pseudomonadati',
            'Pseudomonadati', 'Pseudomonadati', 'Pseudomonadati',
            'Pseudomonadati', 'Pseudomonadati', 'Pseudomonadati',
            'Pseudomonadati', 'Pseudomonadati', 'Pseudomonadati',
            'Metazoa', 'Metazoa', 'Metazoa', 'Metazoa', 'Metazoa',
            'Metazoa', 'Metazoa', 'Metazoa'],
        PHYLUM_KEY: [
            'Chordata', 'Chordata', 'Chordata', 'Chordata', 'Chordata',
            'Chordata', 'Chordata', 'Chordata', 'Chordata', 'Chordata',
            'Chordata', 'Chordata', 'Chordata', 'Chordata', 'Chordata',
            'Chordata', 'Chordata', 'Chordata', 'Chordata', 'Bacteroidota',
            'Bacteroidota', 'Bacteroidota', 'Bacteroidota',
            'Verrucomicrobiota', 'Bacteroidota', 'Bacteroidota',
            'Bacteroidota', 'Bacteroidota', 'Bacteroidota', 'Chordata',
            'Chordata', 'Chordata', 'Chordata', 'Chordata', 'Chordata',
            'Chordata', 'Chordata'],
        CLASS_KEY: [
            'Mammalia', 'Mammalia', 'Mammalia', 'Mammalia', 'Mammalia',
            'Mammalia', 'Mammalia', 'Mammalia', 'Mammalia', 'Mammalia',
            'Mammalia', 'Mammalia', 'Mammalia', 'Mammalia', 'Mammalia',
            'Mammalia', 'Mammalia', 'Mammalia', 'Mammalia', 'Bacteroidia',
            'Bacteroidia', 'Bacteroidia', 'Bacteroidia',
            'Verrucomicrobiia', 'Bacteroidia', 'Bacteroidia',
            'Bacteroidia', 'Bacteroidia', 'Bacteroidia', 'Mammalia',
            'Mammalia', 'Mammalia', 'Mammalia', 'Mammalia', 'Mammalia',
            'Mammalia', 'Mammalia'],
        ORDER_KEY: [
            'Primates', 'Primates', 'Primates', 'Primates', 'Primates',
            'Primates', 'Primates', 'Primates', 'Primates', 'Primates',
            'Primates', 'Primates', 'Primates', 'Primates', 'Primates',
            'Primates', 'Primates', 'Primates', 'Primates',
            'Bacteroidales', 'Bacteroidales', 'Bacteroidales',
            'Bacteroidales', 'Verrucomicrobiales', 'Bacteroidales',
            'Bacteroidales', 'Bacteroidales', 'Bacteroidales',
            'Bacteroidales', 'Primates', 'Primates', 'Primates',
            'Primates', 'Primates', 'Primates', 'Primates', 'Primates'],
        FAMILY_KEY: [
            'Hominidae', 'Hominidae', 'Hominidae', 'Hominidae',
            'Hominidae', 'Hominidae', 'Hominidae', 'Hominidae',
            'Hominidae', 'Hominidae', 'Hominidae', 'Hominidae',
            'Hominidae', 'Hominidae', 'Hominidae', 'Hominidae',
            'Hominidae', 'Hominidae', 'Hominidae', 'Bacteroidaceae',
            'Bacteroidaceae', 'Bacteroidaceae', 'Bacteroidaceae',
            'Akkermansiaceae', 'Bacteroidaceae', 'Bacteroidaceae',
            'Bacteroidaceae', 'Bacteroidaceae', 'Bacteroidaceae',
            'Hominidae', 'Hominidae', 'Hominidae', 'Hominidae',
            'Hominidae', 'Hominidae', 'Hominidae', 'Hominidae'],
        GENUS_KEY: [
            'Homo', 'Homo', 'Homo', 'Homo', 'Homo', 'Homo', 'Homo', 'Homo',
            'Homo', 'Homo', 'Homo', 'Homo', 'Homo', 'Homo', 'Homo', 'Homo',
            'Homo', 'Homo', 'Homo', 'Bacteroides', 'Bacteroides',
            'Bacteroides', 'Bacteroides', 'Akkermansia', 'Bacteroides',
            'Bacteroides', 'Bacteroides', 'Bacteroides', 'Bacteroides',
            'Homo', 'Homo', 'Homo', 'Homo', 'Homo', 'Homo', 'Homo',
            'Homo'],
        SPECIES_KEY: [
            'Homo sapiens', 'Homo sapiens', 'Homo sapiens', 'Homo sapiens',
            'Homo sapiens', 'Homo sapiens', 'Homo sapiens', 'Homo sapiens',
            'Homo sapiens', 'Homo sapiens', 'Homo sapiens', 'Homo sapiens',
            'Homo sapiens', 'Homo sapiens', 'Homo sapiens', 'Homo sapiens',
            'Homo sapiens', 'Homo sapiens', 'Homo sapiens',
            'Bacteroides thetaiotaomicron', 'Bacteroides thetaiotaomicron',
            'Bacteroides thetaiotaomicron', 'Bacteroides thetaiotaomicron',
            'Akkermansia muciniphila', 'Bacteroides thetaiotaomicron',
            'Bacteroides thetaiotaomicron', 'Bacteroides thetaiotaomicron',
            'Bacteroides thetaiotaomicron', 'Bacteroides thetaiotaomicron',
            'Homo sapiens', 'Homo sapiens', 'Homo sapiens', 'Homo sapiens',
            'Homo sapiens', 'Homo sapiens', 'Homo sapiens', 'Homo sapiens']
    }

    def test_conduittaxonomyformat_to_dataframe(self):
        input_fname = "database_taxonomy_short.tsv"

        expected_df = pandas.DataFrame(self.expected_dict)

        _, obs_df = self.transform_format(
            ConduitTaxonomyFormat, pandas.DataFrame,
            filename=input_fname)

        assert_frame_equal(obs_df, expected_df)
