% This code implements Euler's method

function main

% Clear previous work.
clc;        % Clear the command window.
clear;      % Clear the workspace (i.e., clear all variables from memory).
close all;  % Close all previously opened figures or images.

% Open an output file.
OutputFile = fopen('ENAS441_pset01_Euler.txt','w');

% Print title to the screen and to the output file.
fprintf('\n OUTPUT FROM Pset1_Euler.m \n\n');
fprintf(OutputFile, '\n OUTPUT FROM Pset1_Euler.m \n\n');

% Initialize some variables.
t0 = 0.0;             % t value at which ODE integration will begin
y0 = 1.0;             % y value at which ODE integration will begin
tfinal = 1.0;         % t value at which ODE integration will end

% Initialize step size and number of steps.
prompt = 'Please input the value of h.\n';
h = input(prompt);    % Approximate desired step size
N = floor ((tfinal-t0)/h + 0.1);  % Total number of steps to be taken
h = (tfinal-t0)/N;    % Actual step size so that integration ends at tfinal

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% -------------------------- Euler's Method -----------------------------
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Print information about the method and the problem to the screen and to the output file.
fprintf(' \n Using Euler''s Method with h = %10.6f to integrate a first-order ODE IVP\n', h);
fprintf(' from t = %10.6f to t = %10.6f with initial y value = %10.6f\n', t0, tfinal, y0);
fprintf(OutputFile, ' Using Euler''s Method with h = %10.6f to integrate a first-order ODE IVP\n', h);
fprintf(OutputFile, ' from t = %10.6f to t = %10.6f with initial y value = %10.6f\n\n', t0, tfinal, y0);

% Print the column headings for the results table.
fprintf('%6s%20s%20s%20s%22s\n', 'i', 't', 'w', 'y', 'GTE');
fprintf(OutputFile, '%6s%20s%20s%20s%22s\n', 'i', 't', 'w', 'y', 'GTE');

% Print a horizontal line below the column headings.
fprintf('%s\n','------------------------------------------------------------------------------------------------');
fprintf(OutputFile, '%s\n','------------------------------------------------------------------------------------------------');

% Prepare for the main loop.
i = 0;
told = t0;
wold = y0;
yactual = y0;
GTE = 0;
maxabsGTE = 0.d0;
tmaxabsGTE = told;

% Print the information for i=0.
fprintf(' %5d             %10.6f          %+1.4e          %+1.4e          %+1.4e\n', i, told, wold, yactual, GTE);
fprintf(OutputFile, ' %5d             %10.6f          %+1.4e          %+1.4e          %+1.4e\n', i, told, wold, yactual, GTE);

% Main loop
for i = 0:N-1
    tnew = told + h;
    fold = f(told, wold);

    % Implement Euler's method
    wnew = wold + h*fold;

    % Calculate the analytical soln at tnew.
    yactual = y(tnew);

    % Calculate GTE and Accumulate |GTE|_max and the t value at which it occurs.
    GTE = yactual - wnew;
    if abs(GTE) > maxabsGTE
        maxabsGTE = abs(GTE);
        tmaxabsGTE = tnew;
    end

    % Print one row of the results table 
    fprintf(' %5d             %10.6f          %+1.4e          %+1.4e          %+1.4e\n', i+1, tnew, wnew, yactual, GTE);
    fprintf(OutputFile, ' %5d             %10.6f          %+1.4e          %+1.4e          %+1.4e\n', i+1, tnew, wnew, yactual, GTE);

    % Prepare for the next time through the loop.
    told = tnew;
    wold = wnew;
end

% Print another horizontal line.
fprintf('%s\n','------------------------------------------------------------------------------------------------');
fprintf(OutputFile, '%s\n','------------------------------------------------------------------------------------------------');

% Print a conclusion statement.
fprintf(' End of integration interval reached after %5d steps.\n |GTE|max = %1.4e at t = %10.6f\n\n',N, maxabsGTE, tmaxabsGTE);
fprintf(OutputFile, ' End of integration interval reached after %5d steps.\n |GTE|max = %1.4e at t = %10.6f\n\n',N, maxabsGTE, tmaxabsGTE);

% Close the output file.
fclose(OutputFile);

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% -------------------------- Other functions -----------------------------
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% function for the RHS of the ODE.  
function answer = f(t, y)

answer = -1*y + t + 1;

return
end

% function for the analytical soln. 
function answer = y(t)

answer = t + exp(-1*t);

return
end
