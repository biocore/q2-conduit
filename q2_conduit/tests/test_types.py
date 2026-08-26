from q2_conduit import (
    ConduitIntensityTable, ConduitCountTable, ConduitTaxonomyTable,
    ConduitIntensityDirectoryFormat, ConduitCountDirectoryFormat,
    ConduitTaxonomyDirectoryFormat,
    PACKAGE_NAME)

from qiime2.plugin.testing import TestPluginBase


class TestTypes(TestPluginBase):
    package = f'{PACKAGE_NAME}.tests'

    def test_conduitintensitytable_semantic_types_registration(self):
        self.assertRegisteredSemanticType(ConduitIntensityTable)
        self.assertSemanticTypeRegisteredToFormat(
            ConduitIntensityTable,
            ConduitIntensityDirectoryFormat)

    # same-pattern-ok: one registration test per type kept explicit
    def test_conduitcounttable_semantic_types_registration(self):
        self.assertRegisteredSemanticType(ConduitCountTable)
        self.assertSemanticTypeRegisteredToFormat(
            ConduitCountTable,
            ConduitCountDirectoryFormat)

    # same-pattern-ok: one registration test per type kept explicit
    def test_conduittaxonomytable_semantic_types_registration(self):
        self.assertRegisteredSemanticType(ConduitTaxonomyTable)
        self.assertSemanticTypeRegisteredToFormat(
            ConduitTaxonomyTable,
            ConduitTaxonomyDirectoryFormat)
