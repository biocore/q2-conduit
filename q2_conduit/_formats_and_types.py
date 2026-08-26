import io
import warnings
import pandas
from typing import Dict, List, Optional, Union
from qiime2.plugin import SemanticType, ValidationError
import qiime2.plugin.model as model

FEATURE_ID_KEY = 'feature-id'

# taxonomy keys
SPECIES_KEY = "species"
GENUS_KEY = "genus"
FAMILY_KEY = "family"
ORDER_KEY = "order"
CLASS_KEY = "class"
PHYLUM_KEY = "phylum"
KINGDOM_KEY = "kingdom"
PROTEIN_ID_KEY = "protein_id"

# intensity keys
PROTEIN_GROUP_KEY = "Protein.Group"
PROTEIN_NAMES_KEY = "Protein.Names"
GENES_KEY = "Genes"
FIRST_PROTEIN_DESCRIPTION_KEY = "First.Protein.Description"
NUM_SEQUENCES_KEY = "N.Sequences"
NUM_PROTEOTYPIC_SEQUENCES_KEY = "N.Proteotypic.Sequences"

# names Conduit's output files carry inside an artifact
INTENSITY_FNAME = "conduit_protein_group_matrix.tsv"
TAXONOMY_FNAME = "conduit_database_taxonomy.tsv"

# Types
ConduitIntensityTable = SemanticType("ConduitIntensityTable")
ConduitTaxonomyTable = SemanticType("ConduitTaxonomyTable")

# kept registered so artifacts imported before the rename still resolve
ConduitCountTable = SemanticType("ConduitCountTable")


# Formats
class ConduitIntensityFormat(model.TextFileFormat):
    """Represents a tab-delimited intensity file produced by Conduit."""

    def _validate_(self, level):
        expected_columns = [PROTEIN_GROUP_KEY, PROTEIN_NAMES_KEY, GENES_KEY,
                            FIRST_PROTEIN_DESCRIPTION_KEY, NUM_SEQUENCES_KEY,
                            NUM_PROTEOTYPIC_SEQUENCES_KEY]
        _validate_text_file(
            self.path, expected_separator='\t',
            expected_columns=expected_columns,
            # expect at least one sample column
            expected_min_col_len=len(expected_columns) + 1
        )

    # df converter or "extract" will need to drop all the other columns except
    # the protein group column and the sample columns (at the end, after
    # `N.Proteotypic.Sequences` column)

    # also will need to split protein group entries that contain one or more
    # ';' characters; what then? Give each its own row with the same
    # sample intensities? Or just keep the first one and drop the rest? Or?

    # also, some samples have "NA" for intensities;  I don't
    # see any actual zeroes ...


class ConduitCountFormat(ConduitIntensityFormat):
    """Deprecated predecessor of ConduitIntensityFormat.

    Validation is inherited unchanged; the only added behavior is a
    warning raised when new data is created under the deprecated name.
    """

    def _validate_(self, level):
        # a fresh import validates at 'max', while routine use of an
        # already-imported artifact validates at 'min', so gating on 'max'
        # warns whoever creates new deprecated data without nagging anyone
        # working with data imported before the rename
        if level == 'max':
            warnings.warn(
                "ConduitCountTable is deprecated: the values it holds are "
                "intensities, not counts. Import new data as "
                "ConduitIntensityTable. Artifacts already imported as "
                "ConduitCountTable remain usable.",
                FutureWarning)
        super()._validate_(level)


class ConduitTaxonomyFormat(model.TextFileFormat):
    """Represents a tsv-delimited database taxonomy file output by Conduit."""

    def _validate_(self, level):
        _validate_text_file(
            self.path, expected_separator='\t',
            expected_columns=[PROTEIN_ID_KEY, KINGDOM_KEY, PHYLUM_KEY,
                              CLASS_KEY, ORDER_KEY, FAMILY_KEY, GENUS_KEY,
                              SPECIES_KEY],)


ConduitIntensityDirectoryFormat = model.SingleFileDirectoryFormat(
    'ConduitIntensityDirectoryFormat', INTENSITY_FNAME,
    ConduitIntensityFormat)

# keeps its original name string so pre-rename archives still resolve
ConduitCountDirectoryFormat = model.SingleFileDirectoryFormat(
    'ConduitCountDirectoryFormat', INTENSITY_FNAME, ConduitCountFormat)

ConduitTaxonomyDirectoryFormat = model.SingleFileDirectoryFormat(
    'ConduitTaxonomyDirectoryFormat', TAXONOMY_FNAME, ConduitTaxonomyFormat)


def _validate_text_file(fp_or_stream: Union[str, io.TextIOWrapper],
                        expected_separator: str,
                        expected_columns: Union[Dict[int, str], List[str]],
                        expected_min_col_len: Optional[int] = None
                        ) -> pandas.DataFrame:
    """
    Validate text file against expected structure; if valid, return DataFrame.

    Validate that the file is parseable with the specified separator,
    that it has at least the number and identity of expected columns
    (in the expected locations, if they are specified as fixed), and that it
    has at least one record. Note that we don't validate the values in
    the columns, as we don't know what they should be.

    Parameters
    ----------
    fp_or_stream : str or io.TextIOWrapper
        The file path or a file-like object to read the data from.
    expected_separator : str
        The separator used in the file (e.g., '\t' for tab-separated, ',' for
        comma-separated).
    expected_columns : dict or list
        If a dict, the keys are the zero-based column indices and the values
        are the expected column names *of those specific columns*. If a list,
        the values are expected column names (without location requirements).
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

    validation_msgs = []
    if isinstance(expected_columns, dict):
        # if the expected columns are a dict, the keys are the zero-based
        # column indices and the values are the expected column names
        for col_idx, col_name in expected_columns.items():
            if col_idx >= len(df.columns) or df.columns[col_idx] != col_name:
                validation_msgs.append(
                    f"Expected column at index {col_idx} to be '{col_name}', "
                    f"but got '{df.columns[col_idx]}'")
    else:
        # if the expected columns are a list, we just check that these columns
        # are present in the DataFrame
        for col_name in expected_columns:
            if col_name not in df.columns:
                validation_msgs.append(
                    f"Expected column '{col_name}' to be present, "
                    f"but got {df.columns}")
    # endif isinstance(expected_columns, dict)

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
