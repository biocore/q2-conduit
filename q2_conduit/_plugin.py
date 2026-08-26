import pandas
from q2_conduit._formats_and_types import PROTEIN_ID_KEY, KINGDOM_KEY, \
    PHYLUM_KEY, CLASS_KEY, ORDER_KEY, FAMILY_KEY, GENUS_KEY, SPECIES_KEY

SAMPLE_ID_KEY = 'sample-id'
TAXON_KEY = 'Taxon'
FEATURE_KEY = 'Feature ID'


# NB: Because there is a transformer on the plugin that can turn a
# ConduitIntensityTable (which is what the plugin gets as its first
# argument) into a pandas.DataFrame, and another that can turn a
# ConduitTaxonomyTable (which is what the plugin gets as its second argument)
# into a pandas.DataFrame, those transformations will be done
# automagically and this will receive pandas.DataFrames as its arguments.
def extract(
        conduit_intensities: pandas.DataFrame,
        conduit_taxonomy: pandas.DataFrame) -> \
        (pandas.DataFrame, pandas.DataFrame):

    """Turn Conduit data into a featuretable dataframe and a taxonomy dataframe

    Parameters
    ----------
    conduit_intensities : pandas.DataFrame
        A DataFrame containing the content of a Conduit protein intensity file.
    conduit_taxonomy : pandas.DataFrame
        A DataFrame containing the content of a Conduit taxonomy file.

    Returns
    -------
    feature_table_df : pandas.DataFrame
        A DataFrame containing the Conduit intensities linked to sample ids
        and the original conduit protein feature ids.
    taxonomy_df : pandas.DataFrame
        A DataFrame linking the original conduit protein feature ids to
        the QIIME 2 taxonomy format.
    """

    # Generate the taxonomy result
    taxonomy_df = conduit_taxonomy[[PROTEIN_ID_KEY]].copy()
    taxonomy_df[TAXON_KEY] = conduit_taxonomy.apply(
        lambda x: _generate_taxonomy_str(x), axis=1)
    taxonomy_df.fillna("", inplace=True)
    taxonomy_df.set_index(PROTEIN_ID_KEY, inplace=True)
    taxonomy_df.index.name = FEATURE_KEY

    # Generate the feature table
    # start by dropping the 2nd through 6th column and keeping everything after
    desired_col_names = \
        [conduit_intensities.columns[0]] + \
        list(conduit_intensities.columns[6:])
    feature_table_df = conduit_intensities[desired_col_names].copy()

    # turn into a df without more than one protein id in each first-col cell
    feature_table_df = _resolve_multiprotein_records(feature_table_df)

    # turn the values in the first column (the protein ids) into the index,
    # then transpose the df, at which point the index (the protein ids) will
    # become the columns, and the sample ids will be the index.
    # This is because the built-in QIIME 2 transformer in
    # q2-types/q2_types/feature_table/_transformer.py's _dataframe_to_table
    # method turns a df into a biom table this way:
    # biom.Table(df.T.values, observation_ids=df.columns, sample_ids=df.index)
    feature_table_df.set_index(feature_table_df.columns[0], inplace=True)
    feature_table_df = feature_table_df.T
    feature_table_df.columns.name = None
    feature_table_df.index.name = SAMPLE_ID_KEY

    # biom tables can't have nans, so we fill them with 0
    feature_table_df.fillna(0, inplace=True)

    return feature_table_df, taxonomy_df


def _generate_taxonomy_str(row):
    """Generate a QIIME 2 taxonomy string from a row of the taxonomy DataFrame.

    Parameters
    ----------
    row : pandas.Series
        A row of the conduit taxonomy DataFrame.

    Returns
    -------
    str
        A string formatted as "k__<kingdom value>; p__<phylum value>; <etc>".
        Any missing values will be left out of the string (e.g., if there is
        no genus but there is a family and a species, the string will not
        include "g__<genus value>" and will instead look like
        "f__<family value>; s__<species value>").
    """

    taxonomy_levels = [KINGDOM_KEY, PHYLUM_KEY, CLASS_KEY,
                       ORDER_KEY, FAMILY_KEY, GENUS_KEY, SPECIES_KEY]

    taxonomy_pieces = []
    for level in taxonomy_levels:
        if pandas.isnull(row[level]):
            continue

        # get and lowercase the first letter of the level
        level_initial = level[0].lower()
        taxonomy_pieces.append(f"{level_initial}__{row[level].strip()}")

    # join with the separator rather than terminating each rank with it; a
    # trailing semicolon asserts a further, empty rank
    result = "; ".join(taxonomy_pieces)
    return result


def _resolve_multiprotein_records(df_with_multiproteins):
    # identify records that contain a semicolon in the first column's value
    multiprotein_records_mask = \
        df_with_multiproteins.iloc[:, 0].str.contains(';', na=False)

    # drop those multiprotein records
    resolved_df = df_with_multiproteins[~multiprotein_records_mask]
    return resolved_df
