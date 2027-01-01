#include <fstream>

#include <common/types.h>
#include <gtest/gtest.h>

#include "config_reader.h"
#include "environment.h"

using namespace physicore;
using namespace physicore::mechanics::physicell;

namespace {
// Helper to create a complete test XML with domain and overall sections
std::string create_complete_xml(const std::string& microenv_section, const std::string& cell_defs_section,
								const std::string& domain_section = "", const std::string& overall_section = "",
								const std::string& initial_conditions_section = "")
{
	const std::string domain = domain_section.empty() ? R"(
	<domain>
	<x_min>-500</x_min>
<x_max>500</x_max>
<y_min>-500</y_min>
<y_max>500</y_max>
<z_min>-10</z_min>
<z_max>10</z_max>
<dx>20</dx>
<dy>20</dy>
<dz>20</dz>
<use_2D>true</use_2D>
</domain>)"
													  : domain_section;

	const std::string overall = overall_section.empty() ? R"(
<overall>
<max_time>14400</max_time>
<time_units>min</time_units>
<space_units>micron</space_units>
<dt_mechanics>0.1</dt_mechanics>
</overall>)"
														: overall_section;

	return R"(<?xml version="1.0"?>
<PhysiCell_settings version="devel-version">)"
		   + domain + overall + microenv_section + cell_defs_section + initial_conditions_section + R"(
	</PhysiCell_settings>)";
}

constexpr const char* minimal_cell_definitions = R"(
<cell_definitions>
<cell_definition name="cell1" ID="0">
<phenotype>
<volume>
<total>1000</total>
</volume>
<mechanics>
<cell_cell_adhesion_strength>0.0</cell_cell_adhesion_strength>
<cell_cell_repulsion_strength>0.0</cell_cell_repulsion_strength>
<relative_maximum_adhesion_distance>1.0</relative_maximum_adhesion_distance>
<attachment_elastic_constant>0.0</attachment_elastic_constant>
<attachment_rate>0.0</attachment_rate>
<detachment_rate>0.0</detachment_rate>
</mechanics>
<motility>
<speed>0</speed>
<persistence_time>0</persistence_time>
<migration_bias>0</migration_bias>
</motility>
</phenotype>
</cell_definition>
</cell_definitions>)";

// Helper to create a test XML with the given <mechanics_voxel_size> tag, which may be empty
std::string create_xml_with_voxel_size(const std::string& voxel_size_tag)
{
	const std::string options = R"(
<options>
<virtual_wall_at_domain_edge>true</virtual_wall_at_domain_edge>
<disable_automated_spring_adhesions>false</disable_automated_spring_adhesions>
)" + voxel_size_tag + R"(
</options>)";

	return create_complete_xml("", minimal_cell_definitions + options);
}

class MechanicsConfigReaderTest : public ::testing::Test
{
protected:
	std::filesystem::path test_config_file;

	void SetUp() override
	{
		// Tests can run in parallel, so each of them needs its own file.
		const std::string test_name = ::testing::UnitTest::GetInstance()->current_test_info()->name();
		test_config_file = "test_mechanics_config_" + test_name + ".xml";
	}

	void TearDown() override
	{
		if (std::filesystem::exists(test_config_file))
		{
			std::filesystem::remove(test_config_file);
		}
	}

	void write_config(const std::string& xml_content)
	{
		std::ofstream ofs(test_config_file);
		ofs << xml_content;
		ofs.close();
	}
};
} // namespace

// ============================================================================
// TESTS FOR DOMAIN CONFIGURATION
// ============================================================================

TEST_F(MechanicsConfigReaderTest, DomainConfig_ParsesAllFields)
{
	const std::string custom_domain = R"(
<domain>
<x_min>-1000</x_min>
<x_max>1000</x_max>
<y_min>-750</y_min>
<y_max>750</y_max>
<z_min>-50</z_min>
<z_max>50</z_max>
<dx>25</dx>
<dy>25</dy>
<dz>25</dz>
<use_2D>false</use_2D>
</domain>)";

	const std::string microenv = R"(
<microenvironment_setup>
<variable name="oxygen" ID="0" />
</microenvironment_setup>)";

	const std::string cells = R"(
<cell_definitions>
<cell_definition name="default cell" ID="0">
<phenotype>
<volume>
<total>1000</total>
</volume>
<mechanics>
<cell_cell_adhesion_strength>0.4</cell_cell_adhesion_strength>
<cell_cell_repulsion_strength>10.0</cell_cell_repulsion_strength>
<relative_maximum_adhesion_distance>1.25</relative_maximum_adhesion_distance>
<cell_adhesion_affinities>
<cell_adhesion_affinity name="default cell">1.0</cell_adhesion_affinity>
</cell_adhesion_affinities>
<attachment_elastic_constant>0.5</attachment_elastic_constant>
<attachment_rate>10.0</attachment_rate>
<detachment_rate>0.1</detachment_rate>
</mechanics>
<motility>
<speed>2.0</speed>
<persistence_time>5.0</persistence_time>
<migration_bias>0.5</migration_bias>
<options>
<enabled>false</enabled>
<use_2D>false</use_2D>
</options>
</motility>
</phenotype>
</cell_definition>
</cell_definitions>)";

	write_config(create_complete_xml(microenv, cells, custom_domain));
	auto config = parse_simulation_parameters(test_config_file);

	// Verify domain configuration
	EXPECT_DOUBLE_EQ(config.domain.x_min, -1000.0);
	EXPECT_DOUBLE_EQ(config.domain.x_max, 1000.0);
	EXPECT_DOUBLE_EQ(config.domain.y_min, -750.0);
	EXPECT_DOUBLE_EQ(config.domain.y_max, 750.0);
	EXPECT_DOUBLE_EQ(config.domain.z_min, -50.0);
	EXPECT_DOUBLE_EQ(config.domain.z_max, 50.0);
	EXPECT_DOUBLE_EQ(config.domain.dx, 25.0);
	EXPECT_DOUBLE_EQ(config.domain.dy, 25.0);
	EXPECT_DOUBLE_EQ(config.domain.dz, 25.0);
	EXPECT_FALSE(config.domain.use_2D);
}

TEST_F(MechanicsConfigReaderTest, DomainConfig_2DFlag)
{
	const std::string custom_domain = R"(
<domain>
<x_min>-500</x_min>
<x_max>500</x_max>
<y_min>-500</y_min>
<y_max>500</y_max>
<z_min>-10</z_min>
<z_max>10</z_max>
<dx>20</dx>
<dy>20</dy>
<dz>20</dz>
<use_2D>true</use_2D>
</domain>)";

	const std::string microenv = R"(
<microenvironment_setup>
<variable name="oxygen" ID="0" />
</microenvironment_setup>)";

	const std::string cells = R"(
<cell_definitions>
<cell_definition name="cell1" ID="0">
<phenotype>
<volume>
<total>1000</total>
</volume>
<mechanics>
<cell_cell_adhesion_strength>0.0</cell_cell_adhesion_strength>
<cell_cell_repulsion_strength>0.0</cell_cell_repulsion_strength>
<relative_maximum_adhesion_distance>1.0</relative_maximum_adhesion_distance>
<cell_adhesion_affinities>
<cell_adhesion_affinity name="cell1">1.0</cell_adhesion_affinity>
</cell_adhesion_affinities>
<attachment_elastic_constant>0.0</attachment_elastic_constant>
<attachment_rate>0.0</attachment_rate>
<detachment_rate>0.0</detachment_rate>
</mechanics>
<motility>
<speed>0</speed>
<persistence_time>0</persistence_time>
<migration_bias>0</migration_bias>
<options>
<enabled>false</enabled>
<use_2D>true</use_2D>
</options>
</motility>
</phenotype>
</cell_definition>
</cell_definitions>)";

	write_config(create_complete_xml(microenv, cells, custom_domain));
	auto config = parse_simulation_parameters(test_config_file);

	EXPECT_TRUE(config.domain.use_2D);
}

// ============================================================================
// TESTS FOR OVERALL CONFIGURATION
// ============================================================================

TEST_F(MechanicsConfigReaderTest, OverallConfig_ParsesAllFields)
{
	const std::string custom_overall = R"(
<overall>
<max_time>28800</max_time>
<time_units>hours</time_units>
<space_units>millimeters</space_units>
<dt_mechanics>0.05</dt_mechanics>
</overall>)";

	const std::string microenv = R"(
<microenvironment_setup>
<variable name="glucose" ID="0" />
</microenvironment_setup>)";

	const std::string cells = R"(
<cell_definitions>
<cell_definition name="default" ID="0">
<phenotype>
<volume>
<total>1000</total>
</volume>
<mechanics>
<cell_cell_adhesion_strength>0.0</cell_cell_adhesion_strength>
<cell_cell_repulsion_strength>0.0</cell_cell_repulsion_strength>
<relative_maximum_adhesion_distance>1.0</relative_maximum_adhesion_distance>
<cell_adhesion_affinities>
<cell_adhesion_affinity name="default">1.0</cell_adhesion_affinity>
</cell_adhesion_affinities>
<attachment_elastic_constant>0.0</attachment_elastic_constant>
<attachment_rate>0.0</attachment_rate>
<detachment_rate>0.0</detachment_rate>
</mechanics>
<motility>
<speed>0</speed>
<persistence_time>0</persistence_time>
<migration_bias>0</migration_bias>
<options>
<enabled>false</enabled>
<use_2D>false</use_2D>
</options>
</motility>
</phenotype>
</cell_definition>
</cell_definitions>)";

	write_config(create_complete_xml(microenv, cells, "", custom_overall));
	auto config = parse_simulation_parameters(test_config_file);

	// Verify overall configuration
	EXPECT_DOUBLE_EQ(config.overall.max_time, 28800.0);
	EXPECT_EQ(config.overall.time_units, "hours");
	EXPECT_EQ(config.overall.space_units, "millimeters");
	EXPECT_DOUBLE_EQ(config.overall.dt_mechanics, 0.05);
}

TEST_F(MechanicsConfigReaderTest, OverallConfig_DifferentTimeUnits)
{
	const std::string custom_overall = R"(
<overall>
<max_time>3600</max_time>
<time_units>seconds</time_units>
<space_units>micron</space_units>
<dt_mechanics>0.1</dt_mechanics>
</overall>)";

	const std::string microenv = R"(
<microenvironment_setup>
<variable name="substrate1" ID="0" />
</microenvironment_setup>)";

	const std::string cells = R"(
<cell_definitions>
<cell_definition name="cell" ID="0">
<phenotype>
<volume>
<total>1000</total>
</volume>
<mechanics>
<cell_cell_adhesion_strength>0.0</cell_cell_adhesion_strength>
<cell_cell_repulsion_strength>0.0</cell_cell_repulsion_strength>
<relative_maximum_adhesion_distance>1.0</relative_maximum_adhesion_distance>
<cell_adhesion_affinities>
<cell_adhesion_affinity name="cell">1.0</cell_adhesion_affinity>
</cell_adhesion_affinities>
<attachment_elastic_constant>0.0</attachment_elastic_constant>
<attachment_rate>0.0</attachment_rate>
<detachment_rate>0.0</detachment_rate>
</mechanics>
<motility>
<speed>0</speed>
<persistence_time>0</persistence_time>
<migration_bias>0</migration_bias>
<options>
<enabled>false</enabled>
<use_2D>false</use_2D>
</options>
</motility>
</phenotype>
</cell_definition>
</cell_definitions>)";

	write_config(create_complete_xml(microenv, cells, "", custom_overall));
	auto config = parse_simulation_parameters(test_config_file);

	EXPECT_EQ(config.overall.time_units, "seconds");
	EXPECT_EQ(config.overall.space_units, "micron");
}

// ============================================================================
// POSITIVE TESTS FOR MECHANICS PARAMETERS
// ============================================================================

TEST_F(MechanicsConfigReaderTest, ParsesBasicMechanicsParameters)
{
	const std::string microenv = R"(
<microenvironment_setup>
<variable name="oxygen" ID="0" />
<variable name="glucose" ID="1" />
</microenvironment_setup>)";

	const std::string cells = R"(
<cell_definitions>
<cell_definition name="default cell" ID="0">
<phenotype>
<volume>
<total>1000</total>
</volume>
<mechanics>
<cell_cell_adhesion_strength>0.4</cell_cell_adhesion_strength>
<cell_cell_repulsion_strength>10.0</cell_cell_repulsion_strength>
<relative_maximum_adhesion_distance>1.25</relative_maximum_adhesion_distance>
<cell_adhesion_affinities>
<cell_adhesion_affinity name="default cell">1.0</cell_adhesion_affinity>
</cell_adhesion_affinities>
<attachment_elastic_constant>0.5</attachment_elastic_constant>
<attachment_rate>10.0</attachment_rate>
<detachment_rate>0.1</detachment_rate>
</mechanics>
<motility>
<speed>2.0</speed>
<persistence_time>5.0</persistence_time>
<migration_bias>0.5</migration_bias>
<options>
<enabled>true</enabled>
<use_2D>true</use_2D>
</options>
</motility>
</phenotype>
</cell_definition>
</cell_definitions>)";

	write_config(create_complete_xml(microenv, cells));

	auto config = parse_simulation_parameters(test_config_file);

	// Basic verification
	ASSERT_EQ(config.cell_types.size(), 1U);
	EXPECT_EQ(config.cell_types[0].name, "default cell");

	// Mechanics parameters
	const auto& params = config.cell_types[0];
	EXPECT_DOUBLE_EQ(params.cell_cell_adhesion_strength, 0.4);
	EXPECT_DOUBLE_EQ(params.cell_cell_repulsion_strength, 10.0);
	EXPECT_DOUBLE_EQ(params.relative_maximum_adhesion_distance, 1.25);

	// Attachment parameters
	EXPECT_DOUBLE_EQ(params.attachment_elastic_constant, 0.5);
	EXPECT_DOUBLE_EQ(params.attachment_rate, 10.0);
	EXPECT_DOUBLE_EQ(params.detachment_rate, 0.1);

	// Motility parameters
	EXPECT_TRUE(params.is_motile);
	EXPECT_DOUBLE_EQ(params.migration_speed, 2.0);
	EXPECT_DOUBLE_EQ(params.persistence_time, 5.0);
	EXPECT_DOUBLE_EQ(params.migration_bias, 0.5);
}

TEST_F(MechanicsConfigReaderTest, ParseOptions)
{
	const std::string microenv = R"(
<microenvironment_setup>
<variable name="oxygen" ID="0" />
<variable name="glucose" ID="1" />
</microenvironment_setup>)";

	const std::string cells = R"(
<cell_definitions>
<cell_definition name="default cell" ID="0">
<phenotype>
<volume>
<total>1000</total>
</volume>
<mechanics>
<cell_cell_adhesion_strength>0.4</cell_cell_adhesion_strength>
<cell_cell_repulsion_strength>10.0</cell_cell_repulsion_strength>
<relative_maximum_adhesion_distance>1.25</relative_maximum_adhesion_distance>
<cell_adhesion_affinities>
<cell_adhesion_affinity name="default cell">1.0</cell_adhesion_affinity>
</cell_adhesion_affinities>
<attachment_elastic_constant>0.5</attachment_elastic_constant>
<attachment_rate>10.0</attachment_rate>
<detachment_rate>0.1</detachment_rate>
</mechanics>
<motility>
<speed>2.0</speed>
<persistence_time>5.0</persistence_time>
<migration_bias>0.5</migration_bias>
<options>
<enabled>true</enabled>
<use_2D>true</use_2D>
</options>
</motility>
</phenotype>
</cell_definition>
</cell_definitions>
<options>
<virtual_wall_at_domain_edge>true</virtual_wall_at_domain_edge>
<disable_automated_spring_adhesions>false</disable_automated_spring_adhesions>
</options>
)";

	write_config(create_complete_xml(microenv, cells));

	auto config = parse_simulation_parameters(test_config_file);

	// Options verification
	EXPECT_TRUE(config.options.virtual_wall_at_domain_edge);
	EXPECT_FALSE(config.options.disable_automated_spring_adhesions);
}

TEST_F(MechanicsConfigReaderTest, Options_ArePassedToEnvironment)
{
	for (const bool virtual_wall : { false, true })
	{
		for (const bool disable_adhesions : { false, true })
		{
			const std::string options =
				std::string("<options><virtual_wall_at_domain_edge>") + (virtual_wall ? "true" : "false")
				+ "</virtual_wall_at_domain_edge><disable_automated_spring_adhesions>"
				+ (disable_adhesions ? "true" : "false") + "</disable_automated_spring_adhesions></options>";
			write_config(create_complete_xml("", minimal_cell_definitions + options));

			const auto env = environment::create_from_config(test_config_file);

			EXPECT_EQ(env->virtual_wall_at_domain_edges, virtual_wall) << options;
			EXPECT_EQ(env->automated_spring_adhesion, !disable_adhesions) << options;
		}
	}
}

TEST_F(MechanicsConfigReaderTest, Options_MissingTagKeepsEnvironmentDefaults)
{
	write_config(create_complete_xml("", minimal_cell_definitions));

	const auto env = environment::create_from_config(test_config_file);

	EXPECT_TRUE(env->virtual_wall_at_domain_edges);
	EXPECT_TRUE(env->automated_spring_adhesion);
	EXPECT_EQ(env->mechanics_voxel_size, 30);
}

TEST_F(MechanicsConfigReaderTest, MechanicsVoxelSize_IsParsedAndPassedToEnvironment)
{
	write_config(create_xml_with_voxel_size("<mechanics_voxel_size>45</mechanics_voxel_size>"));

	EXPECT_EQ(parse_simulation_parameters(test_config_file).options.mechanics_voxel_size, 45);
	EXPECT_EQ(environment::create_from_config(test_config_file)->mechanics_voxel_size, 45);
}

TEST_F(MechanicsConfigReaderTest, MechanicsVoxelSize_DefaultsTo30)
{
	write_config(create_xml_with_voxel_size(""));

	EXPECT_EQ(parse_simulation_parameters(test_config_file).options.mechanics_voxel_size, 30);
	EXPECT_EQ(environment::create_from_config(test_config_file)->mechanics_voxel_size, 30);
}

TEST_F(MechanicsConfigReaderTest, MechanicsVoxelSize_InvalidValueThrows)
{
	for (const std::string value : { "0", "-30", "30.5", "nan", "abc", "" })
	{
		write_config(create_xml_with_voxel_size("<mechanics_voxel_size>" + value + "</mechanics_voxel_size>"));

		EXPECT_THROW(parse_simulation_parameters(test_config_file), std::runtime_error) << "value: " << value;
	}
}

TEST_F(MechanicsConfigReaderTest, ParseInitialConditionsFalse)
{
	const std::string microenv = R"(
<microenvironment_setup>
<variable name="oxygen" ID="0" />
<variable name="glucose" ID="1" />
</microenvironment_setup>)";

	const std::string initial_conditions = R"(
<initial_conditions>
<cell_positions type="csv" enabled="false">
<folder>./config</folder>
<filename>cells.csv</filename>
</cell_positions>
</initial_conditions>
)";

	const std::string cells = R"(
<cell_definitions>
<cell_definition name="default cell" ID="0">
<phenotype>
<volume>
<total>1000</total>
</volume>
<mechanics>
<cell_cell_adhesion_strength>0.4</cell_cell_adhesion_strength>
<cell_cell_repulsion_strength>10.0</cell_cell_repulsion_strength>
<relative_maximum_adhesion_distance>1.25</relative_maximum_adhesion_distance>
<cell_adhesion_affinities>
<cell_adhesion_affinity name="default cell">1.0</cell_adhesion_affinity>
</cell_adhesion_affinities>
<attachment_elastic_constant>0.5</attachment_elastic_constant>
<attachment_rate>10.0</attachment_rate>
<detachment_rate>0.1</detachment_rate>
</mechanics>
<motility>
<speed>2.0</speed>
<persistence_time>5.0</persistence_time>
<migration_bias>0.5</migration_bias>
<options>
<enabled>true</enabled>
<use_2D>true</use_2D>
</options>
</motility>
</phenotype>
</cell_definition>
</cell_definitions>
)";

	write_config(create_complete_xml(microenv, cells, initial_conditions));

	auto config = parse_simulation_parameters(test_config_file);

	// Initial conditions verification
	EXPECT_FALSE(config.initial_conditions.cell_positions_file.has_value());
}

TEST_F(MechanicsConfigReaderTest, ParseInitialConditionsTrue)
{
	const std::string microenv = R"(
<microenvironment_setup>
<variable name="oxygen" ID="0" />
<variable name="glucose" ID="1" />
</microenvironment_setup>)";

	const std::string initial_conditions = R"(
<initial_conditions>
<cell_positions type="csv" enabled="true">
<folder>./config</folder>
<filename>cells.csv</filename>
</cell_positions>
</initial_conditions>
)";

	const std::string cells = R"(
<cell_definitions>
<cell_definition name="default cell" ID="0">
<phenotype>
<volume>
<total>1000</total>
</volume>
<mechanics>
<cell_cell_adhesion_strength>0.4</cell_cell_adhesion_strength>
<cell_cell_repulsion_strength>10.0</cell_cell_repulsion_strength>
<relative_maximum_adhesion_distance>1.25</relative_maximum_adhesion_distance>
<cell_adhesion_affinities>
<cell_adhesion_affinity name="default cell">1.0</cell_adhesion_affinity>
</cell_adhesion_affinities>
<attachment_elastic_constant>0.5</attachment_elastic_constant>
<attachment_rate>10.0</attachment_rate>
<detachment_rate>0.1</detachment_rate>
</mechanics>
<motility>
<speed>2.0</speed>
<persistence_time>5.0</persistence_time>
<migration_bias>0.5</migration_bias>
<options>
<enabled>true</enabled>
<use_2D>true</use_2D>
</options>
</motility>
</phenotype>
</cell_definition>
</cell_definitions>
)";

	write_config(create_complete_xml(microenv, cells, initial_conditions));

	auto config = parse_simulation_parameters(test_config_file);

	// Initial conditions verification
	ASSERT_TRUE(config.initial_conditions.cell_positions_file.has_value());
	EXPECT_EQ(config.initial_conditions.cell_positions_file.value(), // NOLINT(bugprone-unchecked-optional-access)
			  "./config/cells.csv");
}

TEST_F(MechanicsConfigReaderTest, CornerCase_NoSubstrates)
{
	const std::string microenv = R"(
<microenvironment_setup>
</microenvironment_setup>)";

	const std::string cells = R"(
<cell_definitions>
<cell_definition name="cell1" ID="0">
<phenotype>
<volume>
<total>1000</total>
</volume>
<mechanics>
<cell_cell_adhesion_strength>0.0</cell_cell_adhesion_strength>
<cell_cell_repulsion_strength>0.0</cell_cell_repulsion_strength>
<relative_maximum_adhesion_distance>1.0</relative_maximum_adhesion_distance>
<cell_adhesion_affinities>
<cell_adhesion_affinity name="cell1">1.0</cell_adhesion_affinity>
</cell_adhesion_affinities>
<attachment_elastic_constant>0.0</attachment_elastic_constant>
<attachment_rate>0.0</attachment_rate>
<detachment_rate>0.0</detachment_rate>
</mechanics>
<motility>
<speed>0</speed>
<persistence_time>0</persistence_time>
<migration_bias>0</migration_bias>
<options>
<enabled>false</enabled>
<use_2D>true</use_2D>
</options>
</motility>
</phenotype>
</cell_definition>
</cell_definitions>)";

	write_config(create_complete_xml(microenv, cells));
	auto config = parse_simulation_parameters(test_config_file);

	// Config should parse successfully even without substrates
	ASSERT_EQ(config.cell_types.size(), 1U);
}

// ============================================================================
// NEGATIVE TESTS
// ============================================================================

TEST_F(MechanicsConfigReaderTest, Negative_MissingRequiredElement)
{
	const std::string microenv = R"(
<microenvironment_setup>
<variable name="oxygen" ID="0" />
</microenvironment_setup>)";

	const std::string cells = R"(
<cell_definitions>
<cell_definition name="cell1" ID="0">
<phenotype>
<volume>
<total>1000</total>
</volume>
<mechanics>
<!-- Missing cell_cell_adhesion_strength (required) -->
<cell_cell_repulsion_strength>0.0</cell_cell_repulsion_strength>
<relative_maximum_adhesion_distance>1.0</relative_maximum_adhesion_distance>
<cell_adhesion_affinities>
<cell_adhesion_affinity name="cell1">1.0</cell_adhesion_affinity>
</cell_adhesion_affinities>
<attachment_elastic_constant>0.0</attachment_elastic_constant>
<attachment_rate>0.0</attachment_rate>
<detachment_rate>0.0</detachment_rate>
</mechanics>
<motility>
<speed>0</speed>
<persistence_time>0</persistence_time>
<migration_bias>0</migration_bias>
<options>
<enabled>false</enabled>
<use_2D>true</use_2D>
</options>
</motility>
</phenotype>
</cell_definition>
</cell_definitions>)";

	write_config(create_complete_xml(microenv, cells));

	// Missing required element should throw
	EXPECT_THROW(parse_simulation_parameters(test_config_file), std::runtime_error);
}

TEST_F(MechanicsConfigReaderTest, Negative_UnknownCellTypeInAffinity)
{
	const std::string microenv = R"(
<microenvironment_setup>
<variable name="oxygen" ID="0" />
</microenvironment_setup>)";

	const std::string cells = R"(
<cell_definitions>
<cell_definition name="cell1" ID="0">
<phenotype>
<volume>
<total>1000</total>
</volume>
<mechanics>
<cell_cell_adhesion_strength>0.0</cell_cell_adhesion_strength>
<cell_cell_repulsion_strength>0.0</cell_cell_repulsion_strength>
<relative_maximum_adhesion_distance>1.0</relative_maximum_adhesion_distance>
<cell_adhesion_affinities>
<cell_adhesion_affinity name="cell1">1.0</cell_adhesion_affinity>
<cell_adhesion_affinity name="unknown_cell">0.5</cell_adhesion_affinity>
</cell_adhesion_affinities>
<attachment_elastic_constant>0.0</attachment_elastic_constant>
<attachment_rate>0.0</attachment_rate>
<detachment_rate>0.0</detachment_rate>
</mechanics>
<motility>
<speed>0</speed>
<persistence_time>0</persistence_time>
<migration_bias>0</migration_bias>
<options>
<enabled>false</enabled>
<use_2D>true</use_2D>
</options>
</motility>
</phenotype>
</cell_definition>
</cell_definitions>)";

	write_config(create_complete_xml(microenv, cells));

	// Unknown cell type should throw
	EXPECT_THROW(parse_simulation_parameters(test_config_file), std::runtime_error);
}
