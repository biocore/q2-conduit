import pandas
from q2_types.feature_table import FeatureTable, Unconstrained
from q2_types.feature_data import FeatureData, Taxonomy
from qiime2.plugin import (Plugin, Citations)
import q2_conduit
from q2_conduit._formats_and_types import (
    ConduitIntensityTable, ConduitIntensityFormat,
    ConduitIntensityDirectoryFormat,
    ConduitCountTable, ConduitCountFormat, ConduitCountDirectoryFormat,
    ConduitTaxonomyTable, ConduitTaxonomyFormat,
    ConduitTaxonomyDirectoryFormat,)


plugin = Plugin(
    name=q2_conduit.PLUGIN_NAME,
    version=q2_conduit.__version__,
    website=q2_conduit.URL,
    package=q2_conduit.PACKAGE_NAME,
    citations=Citations.load(
        q2_conduit.CITATIONS_FNAME, package=q2_conduit.PACKAGE_NAME),
    description=q2_conduit.LONG_DESCRIPTION,
    short_description=q2_conduit.DESCRIPTION,
)

plugin.register_formats(ConduitIntensityFormat,
                        ConduitIntensityDirectoryFormat)
plugin.register_semantic_types(ConduitIntensityTable)
plugin.register_artifact_class(
    ConduitIntensityTable, ConduitIntensityDirectoryFormat,
    description='Conduit per-protein, per-sample intensity measurements.')

# same-pattern-ok: registration kept explicit per type for readability
plugin.register_formats(ConduitCountFormat, ConduitCountDirectoryFormat)
plugin.register_semantic_types(ConduitCountTable)
plugin.register_artifact_class(
    ConduitCountTable, ConduitCountDirectoryFormat,
    description='DEPRECATED alias of ConduitIntensityTable, retained so '
                'artifacts imported under the former name remain usable. '
                'Import new data as ConduitIntensityTable.')

# same-pattern-ok: registration kept explicit per type for readability
plugin.register_formats(ConduitTaxonomyFormat,
                        ConduitTaxonomyDirectoryFormat)
plugin.register_semantic_types(ConduitTaxonomyTable)
plugin.register_artifact_class(
    ConduitTaxonomyTable, ConduitTaxonomyDirectoryFormat,
    description='Conduit-provided per-protein taxonomy assignments.')


@plugin.register_transformer
# load a ConduitIntensityFormat into a dataframe
def _1(ff: ConduitIntensityFormat) -> pandas.DataFrame:
    result = pandas.read_csv(str(ff), sep='\t', header=0)
    return result


@plugin.register_transformer
# same-pattern-ok: one transformer per format kept explicit for readability
# load a ConduitCountFormat into a dataframe; the deprecated format needs its
# own registration because transformers are looked up by exact class
def _2(ff: ConduitCountFormat) -> pandas.DataFrame:
    result = pandas.read_csv(str(ff), sep='\t', header=0)
    return result


@plugin.register_transformer
# same-pattern-ok: one transformer per format kept explicit for readability
# load a ConduitTaxonomyFormat into a dataframe
def _3(ff: ConduitTaxonomyFormat) -> pandas.DataFrame:
    result = pandas.read_csv(str(ff), sep='\t', header=0)
    return result


plugin.methods.register_function(
    function=q2_conduit.extract,
    name='Extract Conduit data for use in QIIME.',
    description=(
        'Extract Conduit data into a feature table and a feature taxonomy.'),
    inputs={'conduit_intensities': ConduitIntensityTable | ConduitCountTable,
            'conduit_taxonomy': ConduitTaxonomyTable},
    input_descriptions={
        'conduit_intensities': "Conduit intensities per protein per sample.",
        'conduit_taxonomy': 'Conduit-provided per protein taxonomy info.'},
    parameters={},
    outputs=[('table', FeatureTable[Unconstrained]),
             ('taxonomy', FeatureData[Taxonomy])],
    output_descriptions={
        'table': 'Output feature table.',
        'taxonomy': 'Output feature metadata.'},
)
