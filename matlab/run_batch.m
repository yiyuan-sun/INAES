function run_batch()
% One solver invocation per row, in the order supplied by the notebook.
batch = load('inputs.mat');
for row = 1:size(batch.inputs, 1)
    run_case(batch.inputs(row,:), row);
end
end

function run_case(design, row)
clear global
global input_design design_id folder_name_
input_design = design;
design_id = row;
folder_name_ = pwd;
% Each original batch job started in a fresh MATLAB session.
rng('default');
simulate_design;
end
