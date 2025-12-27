addpath('problems');
addpath('utils');

Problem = @RRP_1; 
Algorithm = {@GA, 1, 20, 1, 20}; 
PopulationSize = 30;
MaxEvaluations = 1800;

platemo('algorithm', Algorithm, ...
        'problem', Problem, ...
        'N', PopulationSize, ...
        'maxFE', MaxEvaluations);