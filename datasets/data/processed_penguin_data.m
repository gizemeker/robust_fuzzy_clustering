%% Set up the Import Options and import the data
opts = delimitedTextImportOptions("NumVariables", 7);

% Specify range and delimiter
opts.DataLines = [2, 341];
opts.Delimiter = ",";

% Specify column names and types
opts.VariableNames = ["species", "island", "culmen_length_mm", "culmen_depth_mm", "flipper_length_mm", "body_mass_g", "sex"];
opts.VariableTypes = ["categorical", "categorical", "double", "double", "double", "double", "categorical"];

% Specify file level properties
opts.ImportErrorRule = "omitrow";
opts.MissingRule = "omitrow";
opts.ExtraColumnsRule = "ignore";
opts.EmptyLineRule = "read";

% Specify variable properties
opts = setvaropts(opts, ["species", "island", "sex"], "EmptyFieldRule", "auto");

% Import the data
penguins = readtable(strcat(pwd, '/toy-analysis/penguins/data/penguins_size.csv'), opts);
penguins = penguins(:,{'species', 'island', 'culmen_length_mm', 'culmen_depth_mm', 'flipper_length_mm', 'sex'});
% find the center of the penguin data (only the vars used)
penguin_centers = groupsummary(penguins, 'species', 'mean', ...
    {'culmen_length_mm','culmen_depth_mm',  'flipper_length_mm'});

%% Clear temporary variables
clear opts

%% generate outliers

% matlab code for adding outliers for penguins data

% Extract numerical features

target_vars = [penguins.culmen_length_mm, penguins.culmen_depth_mm, ...
    penguins.flipper_length_mm];

% Calculate mean and standard deviation for each feature
mu = mean(target_vars);
sigma = std(target_vars);

% Generate synthetic outliers
numOutliers = 30;
outliers = zeros(numOutliers, size(target_vars, 2));

for i = 1:size(target_vars, 2)
    % Generate outliers as values 3-5 standard deviations away from mean
    outliers(:,i) = mu(i) + randn(numOutliers,1) .* (2 + 2*rand(numOutliers,1)) .* sigma(i);
end

% Combine original data with outliers

outliers = [repmat(missing, 30,2), outliers ,repmat(missing, 30, 1)];
outliers = array2table(outliers);
outliers.Properties.VariableNames = ["species",  "island", "culmen_length_mm", ...
    "culmen_depth_mm", "flipper_length_mm", "sex"];
%%

outliers.sex = categorical(outliers.sex);
outliers.island = categorical(outliers.island);
outliers.species = categorical([repmat("Gentoo",1,10), repmat("Chinstrap",1,10), ...
    repmat("Adelie",1,10)])';
penguins_contaminated = [penguins; outliers];

penguins_contaminated.normalised_culmen_length = normalize(penguins_contaminated.culmen_length_mm);
penguins_contaminated.normalised_culmen_depth = normalize(penguins_contaminated.culmen_depth_mm);
penguins_contaminated.normalised_flipper_length = normalize(penguins_contaminated.flipper_length_mm);

rng(10);
input_data = penguins_contaminated(:,7:9);
input_data = table2array(input_data);

target_vars_contam = [penguins_contaminated.culmen_length_mm,... 
    penguins_contaminated.culmen_depth_mm, ...
    penguins_contaminated.flipper_length_mm];

% Calculate mean and standard deviation for each feature
mu_contaminated = mean(target_vars_contam);
sigma_contaminated = std(target_vars_contam);

clear outliers numOutliers target_vars i mu sigma