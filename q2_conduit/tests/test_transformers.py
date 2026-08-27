import numpy as np
import pandas
from pandas.testing import assert_frame_equal
from qiime2.plugin.testing import TestPluginBase
from q2_conduit import (
    PACKAGE_NAME, ConduitIntensityFormat, ConduitTaxonomyFormat)
from q2_conduit._formats_and_types import (
    PROTEIN_GROUP_KEY, KINGDOM_KEY, PHYLUM_KEY, CLASS_KEY, ORDER_KEY,
    FAMILY_KEY, GENUS_KEY, SPECIES_KEY)


class TestConduitIntensityTableFormatTransformers(TestPluginBase):
    package = f'{PACKAGE_NAME}.tests'

    def test_conduitintensitytableformat_to_dataframe(self):
        input_fname = "protein_group_matrix_short.tsv"

        expected_dict = {
            PROTEIN_GROUP_KEY: [
                'A0A0J6F747', 'A0A5F8MQB6;G3X8Z1', 'UPI000338C22A',
                'UPI00033B380B;UPI00033BB9B4', 'A0A939BDP3',
                'A0AC61R2K3;UPI000EA39E31', 'A0AAD3UM67',
                'A0AC61R0J8;UPI000EA26B0F', 'UPI0003394366'],
            'CB020_P3_E3': [
                240250.765625, 7763117.0, 0.0, 590029.125, 0.0,
                56831.76171875, np.nan, 1506811.5, 177913.734375],
            'CB020_P3_C3': [
                0.0, 37413716.0, np.nan, np.nan, np.nan, 113142.0390625,
                0.0, np.nan, np.nan]}
        expected_df = pandas.DataFrame(expected_dict)

        _, obs_df = self.transform_format(
            ConduitIntensityFormat, pandas.DataFrame,
            filename=input_fname)

        assert_frame_equal(obs_df, expected_df)


# same-pattern-ok: one transformer test class per format kept explicit
class TestConduitTaxonomyFormatTransformers(TestPluginBase):
    package = f'{PACKAGE_NAME}.tests'

    def test_conduittaxonomyformat_to_dataframe(self):
        input_fname = "protein_group_taxonomy_short.tsv"

        expected_dict = {
            PROTEIN_GROUP_KEY: [
                'A0A0J6F747', 'A0A5F8MQB6;G3X8Z1', 'UPI000338C22A',
                'UPI00033B380B;UPI00033BB9B4', 'A0A939BDP3',
                'A0AC61R2K3;UPI000EA39E31', 'A0AAD3UM67',
                'A0AC61R0J8;UPI000EA26B0F', 'UPI0003394366'],
            # the domain column is carried in the file but never consumed
            'domain': [
                'Bacteria', 'Eukaryota', 'Bacteria', 'Bacteria', 'Bacteria',
                'Bacteria', 'Bacteria', 'Bacteria', np.nan],
            KINGDOM_KEY: [
                'Pseudomonadati', 'Metazoa', 'Bacillati', 'Bacillati',
                'Bacillati', 'Bacillati', np.nan, np.nan, np.nan],
            PHYLUM_KEY: [
                'Bacteroidota', 'Chordata', 'Bacillota', 'Bacillota',
                'Bacillota', 'Bacillota', np.nan, np.nan, np.nan],
            CLASS_KEY: [
                'Bacteroidia', 'Mammalia', 'Clostridia', 'Clostridia',
                'Clostridia', 'Clostridia', np.nan, np.nan, np.nan],
            ORDER_KEY: [
                'Bacteroidales', 'Rodentia', 'Lachnospirales',
                'Lachnospirales', 'Eubacteriales', 'Lachnospirales',
                np.nan, np.nan, np.nan],
            FAMILY_KEY: [
                'Tannerellaceae', 'Muridae', 'Lachnospiraceae',
                'Lachnospiraceae', 'Oscillospiraceae', 'Lachnospiraceae',
                np.nan, np.nan, np.nan],
            GENUS_KEY: [
                'Parabacteroides', 'Mus', np.nan, np.nan, np.nan, np.nan,
                np.nan, np.nan, np.nan],
            SPECIES_KEY: [
                'Parabacteroides goldsteinii', 'Mus musculus',
                'Lachnospiraceae bacterium A4',
                'Lachnospiraceae bacterium A4', np.nan, np.nan,
                np.nan, np.nan, np.nan]}
        expected_df = pandas.DataFrame(expected_dict)

        _, obs_df = self.transform_format(
            ConduitTaxonomyFormat, pandas.DataFrame,
            filename=input_fname)

        assert_frame_equal(obs_df, expected_df)
