import pandas
from q2_conduit._formats_and_types import PROTEIN_GROUP_KEY, TAXONOMY_RANK_KEYS

SAMPLE_ID_KEY = 'sample-id'
TAXON_KEY = 'Taxon'
FEATURE_KEY = 'Feature ID'

# what a protein group with no assignment at any reported rank is called
UNASSIGNED_TAXON = 'Unassigned'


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

    Every protein group becomes one feature, including groups naming more than
    one protein; such a group's id is the semicolon-joined protein list Conduit
    reports, and its taxonomy is the lowest common ancestor of its members.
    Conduit writes NA for an unmeasured protein group, which comes out as a
    zero because biom tables cannot hold nulls; a measured zero and an
    unmeasured protein group are therefore indistinguishable in the result.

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
        and the original conduit protein group feature ids.
    taxonomy_df : pandas.DataFrame
        A DataFrame linking the original conduit protein group feature ids to
        the QIIME 2 taxonomy format.
    """

    # Generate the taxonomy result
    taxonomy_df = conduit_taxonomy[[PROTEIN_GROUP_KEY]].copy()
    taxonomy_df[TAXON_KEY] = conduit_taxonomy.apply(
        lambda x: _generate_taxonomy_str(x), axis=1)
    taxonomy_df.set_index(PROTEIN_GROUP_KEY, inplace=True)
    taxonomy_df.index.name = FEATURE_KEY

    # Generate the feature table; every column but the protein group is a
    # sample, so making that column the index leaves the intensities behind.
    # Transposing then puts the protein groups in the columns and the sample
    # ids in the index, because the built-in QIIME 2 transformer in
    # q2-types/q2_types/feature_table/_transformer.py's _dataframe_to_table
    # method turns a df into a biom table this way:
    # biom.Table(df.T.values, observation_ids=df.columns, sample_ids=df.index)
    indexed_intensities_df = conduit_intensities.set_index(PROTEIN_GROUP_KEY)
    feature_table_df = indexed_intensities_df.T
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
        Every rank is present whether or not it has a value, so that the Nth
        rank of one protein group's string is the same rank as the Nth of
        another's; a group with no value at any rank is reported as
        "Unassigned" instead.
    """

    # the ranks' initials are distinct, so each doubles as its QIIME prefix
    taxonomy_pieces = []
    has_assignment = False
    for rank_key in TAXONOMY_RANK_KEYS:
        rank_value = row[rank_key]
        if pandas.isnull(rank_value):
            rank_label = ""
        else:
            rank_label = str(rank_value).strip()
            has_assignment = True

        rank_initial = rank_key[0].lower()
        taxonomy_pieces.append(f"{rank_initial}__{rank_label}")

    if not has_assignment:
        return UNASSIGNED_TAXON

    # join with the separator rather than terminating each rank with it; a
    # trailing semicolon asserts a further, empty rank
    result = "; ".join(taxonomy_pieces)
    return result
