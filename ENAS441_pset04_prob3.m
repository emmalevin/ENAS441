
% this code implements the Shooting Method (and Newton's Method) 
% to solve a 2nd order linear BVP

function main

% Clear previous work.
clc;        % Clear the command window.
clear;      % Clear the workspace (i.e., clear all variables from memory).
close all;  % Close all previously opened figures or images.

% Open an output file.
OutputFile = fopen('ENAS441_pset04_prob3.txt','w');

% Print title to the screen and to the output file.
fprintf('\n OUTPUT FROM ENAS441_pset04_prob3.m \n\n');
fprintf(OutputFile, '\n OUTPUT FROM ENAS441_pset04_prob3.m \n\n');

% Initialize some variables.
a = 0.0;              % x value at which ODE integration will begin
b = 1.0;              % x value at which ODE integration will end
alpha = 4.0;          % y value at which ODE integration will begin
beta = 1.0;           % y value at which ODE integration should end
epsilon = 1.0e-7;     % Tolerance for Newton's method
check = 10.0*epsilon; % Quantity involved in the termination criterion for Newton

prompt = 'Please input the value of h.\n';
h = input(prompt);    % Approximate desired step size
N = floor ((b-a)/h + 0.1);  % Total number of steps to be taken
h = (b-a)/N;          % Actual step size so that integration ends at b

prompt = 'Please input the value of s.\n';
sold = input(prompt); % Initial value of slope

prompt = 'Please input the value of delta s.\n';
deltas = input(prompt);     % Delta s (amount by which s will be perturbed)

% To the screen and to the output file, print some information about the problem
fprintf(' \n We use the Shooting Method (and Newton''s Method) to integrate a 2nd-order Nonlinear ODE BVP.\n');
fprintf(' alpha = %3.3f, beta = %3.3f, the integration interval is [%3.3f, %3.3f] and h = %3.3f, \n', alpha,beta,a,b,h);
fprintf(' initial slope = %3.3f, delta_s = %1.2e, and epsilon = %1.2e \n', sold,deltas,epsilon);
fprintf(OutputFile, ' \n We use the Shooting Method (and Newton''s Method) to integrate a 2nd-order Nonlinear ODE BVP.\n');
fprintf(OutputFile, ' alpha = %3.3f, beta = %3.3f, the integration interval is [%3.3f, %3.3f] and h = %3.3f,\n\n', alpha,beta,a,b,h);
fprintf(OutputFile, ' initial slope = %3.3f, delta_s = %1.2e, and epsilon = %1.2e \n\n', sold,deltas,epsilon);

% Print the title and the column headings for the Newton results table.
fprintf('\n\n%30s\n\n%8s%10s%16s%12s\n', 'NEWTON RESULTS', 'iter.', 'sold', 'w_N(sold)', 'snew');
fprintf(OutputFile, '\n\n%30s\n\n%8s%10s%16s%12s\n', 'NEWTON RESULTS', 'Iter.', 'sold', 'w_N(sold)', 'snew');

% Print a horizontal line below the column headings.
fprintf('%s\n','---------------------------------------------------');
fprintf(OutputFile, '%s\n','---------------------------------------------------');

% Start the main loop here.  Because you won't know ahead of time how many steps will be
% needed to reach convergence, you'll have to replace the 'for' loop with a 'while' loop.

% initiate iteration number 
iter = 0.0;

while check >= epsilon
    % Starting from ICs that involve sold (the unperturbed slope),
    % integrate from x=a to x=b using Modified Euler.
    x = a;
    w1unpert = alpha;
    w2unpert = sold;
    for i = 0:N-1
        [x,w1unpert,w2unpert] = modeuler(h, x, w1unpert, w2unpert);
    end

    % Starting from ICs that involve sold+deltas (the perturbed slope),
    % integrate from x=a to x=b using Modified Euler.
    x = a;
    w1pert = alpha;
    w2pert = sold + deltas;
    for i = 0:N-1
        [x,w1pert,w2pert] = modeuler(h, x, w1pert, w2pert);
    end

    % Update snew (eqn 4 HO 18)
    snew = sold - (w1unpert - beta)/((w1pert - w1unpert)/(deltas));
    
    % calculate |difference| between snew and sold to see if we should stop iterating 
    check = abs(snew - sold);

    % Print one row of the Newton results table.
    fprintf(' %5d   %11.7f   %11.7f   %11.7f\n', iter+1, sold, w1unpert, snew);
    fprintf(OutputFile, ' %5d   %11.7f   %11.7f   %11.7f\n', iter+1, sold, w1unpert, snew);

    % Prepare for next time through the loop.
    sold = snew;

    % calculate the number of iterations of Newton's Method we have gone through
    iter = iter + 1;

    % if lmax has been reached: print out warning and terminate all code
    if iter == 100.0
        fprintf('\n\n Warning: maximum number of iterations has been reached. Try new inputs.\n\n');
        fprintf(OutputFile, '\n\n Warning: maximum number of iterations has been reached. Try new inputs.\n\n');
        return
    end 

end

% Print another horizontal line.
fprintf('%s\n','---------------------------------------------------');
fprintf(OutputFile, '%s\n','---------------------------------------------------');

% Print the title and the column headings for the Modified Euler results table
%for the final integration of the IVP.
fprintf('\n\n%49s\n\n%6s%16s%17s\n', ' MODIFIED EULER RESULTS for FINAL IVP INTEGRATION', 'i', 'x', 'w');
fprintf(OutputFile, '\n\n%49s\n\n%6s%16s%17s\n', ' MODIFIED EULER RESULTS for FINAL IVP INTEGRATION', 'i', 'x', 'w');

% Print another horizontal line.
fprintf('%s\n','---------------------------------------------------');
fprintf(OutputFile, '%s\n','---------------------------------------------------');

% initializing the Modified Euler's Method with the updated slope
i = 0.0;
x = a;
w1unpert = alpha;
w2unpert = sold;

% Print the information for i=0.
fprintf(' %5d       %11.3f        %+11.7f\n', i, x, w1unpert);
fprintf(OutputFile, ' %5d       %11.3f        %+11.7f\n', i, x, w1unpert);

for i = 0:N-1
    [x,w1unpert,w2unpert] = modeuler(h, x, w1unpert, w2unpert);

    % Print table values for each i
    fprintf(' %5d       %11.3f        %+11.7f\n', i+1, x, w1unpert);
    fprintf(OutputFile, ' %5d       %11.3f        %+11.7f\n', i+1, x, w1unpert);
end

% Print another horizontal line.
fprintf('%s\n','---------------------------------------------------');
fprintf(OutputFile, '%s\n','---------------------------------------------------');

% Close the output file.
fclose(OutputFile);

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                                                                         %
% For an IVP consisting of two first-order ODEs, this function does       %
% ONE STEP of Modified Euler.  Variables in the arg list have the         %
% following meanings.                                                     %
%                                                                         %
% h:   step size (input)                                                  %
% x:   x_{i}     (input);  x_{i+1}   (output)                             %
% w1:  w_{1,i}   (input);  w_{1,i+1} (output)                             %
% w2:  w_{2,i}   (input);  w_{2,i+1} (output)                             %
%                                                                         %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [x,w1,w2] = modeuler(h, x, w1, w2)

% note: ki_j (i = each mth IVP in system, 
%             j = the corresponding k of the method)

 % compute k1 for each IVP in system
k1_1 = f1(x,w1,w2);     
k2_1 = f2(x,w1,w2);
% compute next x value
x = x + h;               
% compute w_tilde for each IVP in system
w_tilde_1 = w1 + h*k1_1; 
w_tilde_2 = w2 + h*k2_1;
% compute k2 for each IVP in system
k1_2 = f1(x,w_tilde_1, w_tilde_2);
k2_2 = f2(x,w_tilde_1, w_tilde_2);
% compute new wi+1 term for each IVP in system
w1 = w1 + (h/2)*(k1_1+k1_2);
w2 = w2 + (h/2)*(k2_1+k2_2);

return
end

% function for the RHS of ODE 1
function answer = f1(x, w1, w2)

answer = w2;

return
end
                                                                        
% function for the RHS of ODE 2
function answer = f2(x, w1, w2)

answer = (3/2)*w1^2;

return
end
