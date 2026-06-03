"""
    benchmark_problem_specs()

Return the full registry of migrated OUQ benchmark problem specs. Test groups
filter this registry by family or tag rather than importing family-specific
fixture builders.
"""
benchmark_problem_specs() = vcat(flood_problem_specs(), engagement_zone_problem_specs())
