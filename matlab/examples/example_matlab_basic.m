thisFile = mfilename('fullpath');         % .../matlab/examples/example_matlab_basic.m
thisDir  = fileparts(thisFile);           % .../matlab/examples
rootDir  = fileparts(thisDir);            % .../matlab

addpath(fullfile(rootDir,'problems'));    % -> .../matlab/problems
addpath(fullfile(rootDir,'utils'));       % -> .../matlab/utils


% addpath(genpath('C:\Users\admin\Desktop\PlatEMO'))
rehash;  % optional

% Choose RRP instance
Problem = @RRP_1;
Algorithm = {@GA, 1, 20, 1, 20};
PopulationSize = 30;
MaxEvaluations = 2000;

disp("Running RRP-1 example ...");

result = platemo('algorithm', Algorithm, ...
                 'problem', Problem, ...
                 'N', PopulationSize, ...
                 'maxFE', MaxEvaluations);

% Display best path
bestPath = getappdata(0,'best_dec');
bestF    = getappdata(0,'best_val');

fprintf("Best path found:\n");
disp(bestPath);

fprintf("Best objective value: %.6f\n", bestF);
