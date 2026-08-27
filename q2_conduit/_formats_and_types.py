import io
import pandas
from typing import List, Optional, Union
from qiime2.plugin import SemanticType, ValidationError
import qiime2.plugin.model as model

# the column both of Conduit's output files are keyed on
PROTEIN_GROUP_KEY = "protein_group"

# taxonomy keys
SPECIES_KEY = "species"
GENUS_KEY = "genus"
FAMILY_KEY = "family"
ORDER_KEY = "order"
CLASS_KEY = "class"
PHYLUM_KEY = "phylum"
KINGDOM_KEY = "kingdom"

# the taxonomic ranks this plugin reports, shallowest first; Conduit also
# supplies a domain, which is carried along in the file but not reported
TAXONOMY_RANK_KEYS = (KINGDOM_KEY, PHYLUM_KEY, CLASS_KEY, ORDER_KEY,
                      FAMILY_KEY, GENUS_KEY, SPECIES_KEY)

# names Conduit's output files carry inside an artifact
INTENSITY_FNAME = "conduit_protein_group_matrix.tsv"
TAXONOMY_FNAME = "conduit_protein_group_taxonomy.tsv"

# Types
ConduitIntensityTable = SemanticType("ConduitIntensityTable")
ConduitTaxonomyTable = SemanticType("ConduitTaxonomyTable")


# Formats
class ConduitIntensityFormat(model.TextFileFormat):
    """Represents a tab-delimited intensity file produced by Conduit."""

    def _validate_(self, level):
        intensity_df = _validate_text_file(
            self.path, expected_separator='\t',
            expected_columns=[PROTEIN_GROUP_KEY],
            # the protein group column plus at least one sample column
            expected_min_col_len=2)

        # Every column but the protein group holds sample intensities. Both
        # of Conduit's files are keyed on protein group, so this check is
        # what keeps a taxonomy file from importing as an intensity table.
        sample_col_names = [x for x in intensity_df.columns
                            if x != PROTEIN_GROUP_KEY]
        non_numeric_col_names = [
            x for x in sample_col_names
            if not pandas.api.types.is_numeric_dtype(intensity_df[x])]
        if non_numeric_col_names:
            raise ValidationError(
                "Validation failed for text file:\n"
                "Expected only numeric intensity columns, but got "
                f"non-numeric {non_numeric_col_names}")


# same-pattern-ok: one format class per Conduit output file
class ConduitTaxonomyFormat(model.TextFileFormat):
    """Represents a tab-delimited protein group taxonomy file from Conduit."""

    def _validate_(self, level):
        _validate_text_file(
            self.path, expected_separator='\t',
            expected_columns=[PROTEIN_GROUP_KEY, *TAXONOMY_RANK_KEYS])


ConduitIntensityDirectoryFormat = model.SingleFileDirectoryFormat(
    'ConduitIntensityDirectoryFormat', INTENSITY_FNAME,
    ConduitIntensityFormat)

ConduitTaxonomyDirectoryFormat = model.SingleFileDirectoryFormat(
    'ConduitTaxonomyDirectoryFormat', TAXONOMY_FNAME, ConduitTaxonomyFormat)


def _validate_text_file(fp_or_stream: Union[str, io.TextIOWrapper],
                        expected_separator: str,
                        expected_columns: List[str],
                        expected_min_col_len: Optional[int] = None
                        ) -> pandas.DataFrame:
    """
    Validate text file against expected structure; if valid, return DataFrame.

    Validate that the file is parseable with the specified separator,
    that it has at least the number and identity of expected columns,
    and that it has at least one record. Note that we don't validate the
    values in the columns, as we don't know what they should be.

    Parameters
    ----------
    fp_or_stream : str or io.TextIOWrapper
        The file path or a file-like object to read the data from.
    expected_separator : str
        The separator used in the file (e.g., '\t' for tab-separated, ',' for
        comma-separated).
    expected_columns : list
        The names of columns that must be present, in any position.
    expected_min_col_len : int, optional
        The minimum number of columns expected in the file. If not specified,
        no minimum is enforced.  Note that the minimum number of columns
        is not the same as the number of expected columns, as the file may
        need to also contain additional columns that we can't specify the names
        of ahead of time (e.g., sample names, etc.).

    Returns
    -------
    pandas.DataFrame
        A DataFrame containing the data from the file, if validation passes.

    Raises
    -------
    ValidationError
        If the file does not meet the validation criteria, a ValidationError
        is raised with details about the validation failures.
    """

    df = pandas.read_csv(fp_or_stream, header=0, sep=expected_separator)

    # gather every structural complaint so one pass reports them all
    validation_msgs = []
    for col_name in expected_columns:
        if col_name not in df.columns:
            validation_msgs.append(
                f"Expected column '{col_name}' to be present, "
                f"but got {df.columns}")

    if expected_min_col_len is not None and \
            len(df.columns) < expected_min_col_len:
        validation_msgs.append(
            f"Expected at least {expected_min_col_len} columns, "
            f"but got {len(df.columns)}")

    if len(df) == 0:
        validation_msgs.append("Expected at least one row, but got none")

    if validation_msgs:
        raise ValidationError(
            "Validation failed for text file:\n" +
            "\n".join(validation_msgs))

    return df
