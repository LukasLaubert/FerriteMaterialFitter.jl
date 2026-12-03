using Pkg; Pkg.activate(joinpath(@__DIR__, "..", ".."))
using FerriteMaterialFitter

# Path to the workbook containing all configuration, parameters, and experiment data
xlsx_path = joinpath(@__DIR__, "params+data_PS_VEVPZhao2021.xlsx")

# run_optimization(xlsx_path; mode="test")  # Runs one simulation using the 'Initial value' column
# run_optimization(xlsx_path; mode="sampleParams1")  # Runs one simulation using the 'sampleParams1' column
run_optimization(xlsx_path)  # Runs a full optimization loop to fit the material model
