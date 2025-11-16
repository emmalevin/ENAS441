
% this code implements Euler''s Method with adaptive step-size selection 
% via Richardson  extrapolation to integrate a second-order ODE IVP.

function main

% Clear previous work.
clc;        % Clear the command window.
clear;      % Clear the workspace (i.e., clear all variables from memory).
close all;  % Close all previously opened figures or images.

% Open an output file.
OutputFile = fopen('ENAS441_pset02.txt','w');

% Print title to the screen and to the output file.
fprintf('\n OUTPUT FROM ENAS441_pset02.m \n\n');
fprintf(OutputFile, '\n OUTPUT FROM ENAS441_pset02.m \n\n');

% Initialize some variables.
t0 = 0.0;             % t value at which ODE integration will begin
y10 = 1.0;            % y1 value at which ODE integration will begin
y20 = 0.0;            % y2 value at which ODE integration will begin
tfinal = 15.0;        % t value at which ODE integration will end
h = 0.1;              % Initial step size
hmax = h;             % hmax 
tmax = t0;            % value t at which hmax occurs
hmin = h;             % hmin
tmin = t0;            % value t at which hmin occurs
n = 1.0;              % order of the method

% Initialize bound on |LTE|.
prompt = 'Please input the value of delta.\n';
delta = input(prompt);    % Bound on |LTE| for one step of size hnew

% To the screen and to the output file, print the name of the method and some information 
% about the problem, such as the ICs, the integration interval, and the value of delta.
fprintf(' \n Using Euler''s Method with adaptive step-size selection via Richardson extrapolation to integrate a second-order ODE IVP.');
fprintf('\n Our y_0 = %4.2f, y''_0 = %4.2f, h_initial = %4.2f, integration interval = [%4.2f, %4.2f], and delta = %10.2e \n\n', y10, y20, h, t0, tfinal, delta);
fprintf(OutputFile, ' \n Using Euler''s Method with adaptive step-size selection via Richardson extrapolation to integrate a second-order ODE IVP.');
fprintf(OutputFile, '\n Our y_0 = %4.2f, y''_0 = %4.2f, h_initial = %4.2f, integration interval = [%4.2f, %4.2f], and delta = %10.2e \n\n', y10, y20, h, t0, tfinal, delta);

% Print the column headings for the results table.
fprintf('%6s%9s%22s%27s%26s\n', 'i', 't', 'w_i,1', 'w_i,2', 'w_i');
fprintf(OutputFile, '%6s%9s%22s%27s%26s\n', 'i', 't', 'w_i,1', 'w_i,2', 'w_i');

% Print a horizontal line below the column headings.
fprintf('%s\n','----------------------------------------------------------------------------------------------------');
fprintf(OutputFile, '%s\n','----------------------------------------------------------------------------------------------------');

% Prepare for the main loop.
i = 0;
told = t0;
w1old = y10;
w2old = y20;

% Print the information for i=0.
fprintf(' %5d  %11.7f %9s%13s%14s%13s%7s%+1.4e  %+1.4e\n', i, told, '---', '---', '---', '---', ' ', w1old, w2old);
fprintf(OutputFile, ' %5d  %11.7f %9s%13s%14s%13s%7s%+1.4e  %+1.4e\n', i, told, '---', '---', '---', '---', ' ', w1old, w2old);

% initialize hold at 0th step to start while loop
hold = h;

while told < 15.0
    tnew = told + hold;

    % ensuring that we stop our integration at exactly 1=15
    % reassign tnew to 15 and adjust our h accordingly to ensure this
    if tnew > 15
        tnew = 15.0;         % redefine tnew to be exactly 15
        hold = tnew-told;    % ensure we have an appropriate h interval
    end 

    % evaluate function at initial point in sub-interval,
    % which can be used by both h1 h2 sub-steps
    f1old = f1(told,w1old,w2old);
    f2old = f2(told,w1old,w2old); 
    % evaluating this as a system of eqns, plugging in result from
    % the first equation into the second.

    % ------------------- h1 single step -------------------
    h1 = hold; % initialize substep size

    % Take one step of Euler with step size h1 
    w1newh1 = w1old + h1*f1old; 
    w2newh1 = w2old + h1*f2old;  

    % ------------------- h2 two steps ---------------------
    h2 = hold/2.0; % initialize substep size

    % Take two steps of Euler with step size h2

    % intermediate step using Euler's method
    tintermediate = told + h2;
    
    w1_intermediate_h2 = w1old + h2*f1old;
    w2_intermediate_h2 = w2old + h2*f2old;

    % solve as a system of eqns plutting results from f1 into f2
    f1_intermediate_h2 = f1(tintermediate,w1_intermediate_h2,w2_intermediate_h2);
    f2_intermediate_h2 = f2(tintermediate,w1_intermediate_h2,w2_intermediate_h2);

    w1newh2 = w1_intermediate_h2 + h2*f1_intermediate_h2;  %w_1,i+1,2
    w2newh2 = w2_intermediate_h2 + h2*f2_intermediate_h2;  %w_2,i+1,2

    % ------------------ Calculate new w1, w2, and h ----------

    % find w1new and w2new using eqn 5 on handout 7
    w1new = ((2^n*w1newh2) - w1newh1)/(2^n-1);
    w2new = ((2^n*w2newh2) - w2newh1)/(2^n-1);

    % solve for the new h stepsize using eqn 6 on handout 7
    num1 = delta * (1-(1/(2^n)));
    denom1 = abs(w1newh2 - w1newh1);
    exp1 = 1/(n+1);
    hnew1 = hold * (num1/denom1)^exp1 ;

    num2 = delta * (1-(1/(2^n)));
    denom2 = abs(w2newh2 - w2newh1);
    exp2 = 1/(n+1);
    hnew2 = hold * (num2/denom2)^exp2 ;

    % as per handout 8, to find hnew, take the minimum of the 2 new 
    % calculated h values from the 2 equations of the system
    hnew = min(hnew1,hnew2);
    
    % ------------------ Calculate hmax and hmin -------------

    % calculate hmax as well as the t values at which they occur
    if hnew > hmax
        hmax = hnew;
        tmax = tnew;
    end

    % calculate hmin as well as the t values at which they occur
    % don't include any h values that would result from the truncated
    % interval at which tnew exceeds 15
    if tnew ~= 15
        if hnew < hmin
        hmin = hnew;
        tmin = tnew;
        end
    end 

    % -------------- overwrite variables and output on screen -------------

    % overwrite w1old, w2old, and hold since they're no longer needed
    w1old = w1new;
    w2old = w2new;
    hold = hnew;

    % Print one row of the results table.
    fprintf(' %5d  %11.7f   %+1.4e  %+1.4e   %+1.4e  %+1.4e   %+1.4e  %+1.4e\n', i+1, tnew, w1newh1, w2newh1, w1newh2, w2newh2, w1old, w2old);
    fprintf(OutputFile, ' %5d  %11.7f   %+1.4e  %+1.4e   %+1.4e  %+1.4e   %+1.4e  %+1.4e\n', i+1, tnew, w1newh1, w2newh1, w1newh2, w2newh2, w1old, w2old);

    % Prepare for the next time through the loop.
    told = tnew;
    i = i+1;
end

% Print another horizontal line.
fprintf('%s\n','----------------------------------------------------------------------------------------------------');
fprintf(OutputFile, '%s\n','----------------------------------------------------------------------------------------------------');

% Print a conclusion statement containing steps, hmin, hmax, and t values at hmin and hmax 
fprintf(' End of integration interval reached after %3d steps.\n hmax = %1.4e at t = %1.4f and hmin = %1.4e at t = %1.4f \n\n',i,hmax,tmax,hmin,tmin);
fprintf(OutputFile, ' End of integration interval reached after %3d steps.\n hmax = %1.4e at t = %1.4f and hmin = %1.4e at t = %1.4f \n\n',i,hmax,tmax,hmin,tmin);

% Close the output file.
fclose(OutputFile);

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% -------------------------- Other functions -----------------------------
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% function for the RHS of ODE 1
function answer = f1(t, y1, y2)

answer = y2;

return
end


% function for the RHS of ODE 2
function answer = f2(t, y1, y2)

answer = -1*y1 + 3*(1-y1*y1)*y2;

return
end
