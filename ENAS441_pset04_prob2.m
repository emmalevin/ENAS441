
% this code implements the Shooting Method to solve a 2nd order linear BVP

function main

% Clear previous work.
clc;        % Clear the command window.
clear;      % Clear the workspace (i.e., clear all variables from memory).
close all;  % Close all previously opened figures or images.

% Open an output file.
OutputFile = fopen('ENAS441_pset04_prob2.txt','w');

% Print title to the screen and to the output file.
fprintf('\n OUTPUT FROM ENAS441_pset04_prob2.m \n\n');
fprintf(OutputFile, '\n OUTPUT FROM ENAS441_pset04_prob2.m \n\n');

% Initialize some variables.
a = 0.0;              % x value at which ODE integration will begin
b = 1.0;              % x value at which ODE integration will end
alpha = 2.0;          % y value at which ODE integration will begin
y_0 = 2.0;            % BC at y(0), which will be an IC for the IVPs
y_prime_b = 4.0;      % BC at y'(1), which will be used to calculate c

prompt = 'Please input the value of h.\n';
h = input(prompt);    % Approximate desired step size
N = floor ((b-a)/h + 0.1);  % Total number of steps to be taken
h = (b-a)/N;          % Actual step size so that integration ends at b

% Initialize some more variables.
Np1 = N+1;
u1all = zeros(Np1,1); % Array to store u1 values
v1all = zeros(Np1,1); % Array to store v1 values

prompt = 'Please input the value of s_u.\n';
su = input(prompt);   % Initial value of slope for IVP 1

prompt = 'Please input the value of s_v.\n';
sv = input(prompt);   % Initial value of slope for IVP 2

% To the screen and to the output file, print the name of the method and the values of
% h, su, and sv.
fprintf(' \n We use the Shooting Method with h = %3.3f, su = %3.3f, and sv = %3.3f to integrate a 2nd-order Linear ODE BVP.\n\n', h,su,sv);
fprintf(OutputFile, ' \n We use the Shooting Method with h = %3.3f, su = %3.3f, and sv = %3.3f to integrate a 2nd-order Linear ODE BVP.\n\n', h,su,sv);

% Prepare for the loop to integrate IVP 1.
x = a;    % initial x value at which we begin integrating
u1 = y_0; % initial condition for first IVP of system 
u2 = su;  % initial condition for second IVP of system 
u1all(1) = u1; % set initial condition to array of u1 values

% Loop to integrate IVP 1
for i = 0:N-1
    % Take one step of Modified Euler for IVP 1.
    [x, u1, u2] = modeuler(h, x, u1, u2);

    % Store u1 in u1all(ip1+1), where ip1 = i+1
    ip1 = i+1;
    u1all(ip1+1) = u1;
end

% Prepare for the loop to integrate IVP 2.
x = a;    % initial x value at which we begin integrating
v1 = y_0; % initial condition for first IVP of system 
v2 = sv;  % initial condition for second IVP of system 
v1all(1) = v1;

% Loop to integrate IVP 2
for i = 0:N-1
    % Take one step of Modified Euler for IVP 2.
    [x, v1, v2] = modeuler(h, x, v1, v2);

    % Store v1 in v1all(ip1+1), where ip1 = i+1
    ip1 = i+1;
    v1all(ip1+1) = v1;
end

% Print the column headings for the results table.
fprintf('%6s%9s%13s%13s%12s%13s%14s\n', 'i', 'x', 'u_1', 'v_1', 'w', 'y', 'GTE');
fprintf(OutputFile, '%6s%9s%13s%13s%12s%13s%14s\n', 'i', 'x', 'u_1', 'v_1', 'w', 'y', 'GTE');

% Print a horizontal line below the column headings.
fprintf('%s\n','--------------------------------------------------------------------------------------');
fprintf(OutputFile, '%s\n','--------------------------------------------------------------------------------------');

% Calculate c constant to compute each wi, according to formula 12c HO17.
% Given that we have just looped through all u2/v2 values, u2 and v2 here 
% represent u2(b) and v2(b), which is appropriate for this formula.
c = (y_prime_b - v2)/(u2-v2);

% Prepare for the loop to combine u1all and v1all to produce w.
i = 0;
x = a;
w = alpha;
yactual = alpha;
GTE = 0.0;
maxabsGTE = 0.0;
xmaxabsGTE = x;

% Print the information for i=0.
fprintf(' %5d  %11.7f  %+1.4e  %+1.4e  %+1.4e  %+1.4e  %+1.4e\n', i, x, u1all(1), v1all(1), w, yactual, GTE);
fprintf(OutputFile, ' %5d  %11.7f  %+1.4e  %+1.4e  %+1.4e  %+1.4e  %+1.4e\n', i, x, u1all(1), v1all(1), w, yactual, GTE);

% Loop to combine u1all and v1all to produce w
for i = 0:N-1
    x = x + h;

    % Form the linear combination to get the numerical solution.
    ip1 = i+1;
    w = c*u1all(ip1+1) + (1-c)*v1all(ip1+1);

    % Calculate the analytical soln at x.  This step would not normally be part of a numerical 
    % method, because for a practical problem the analytical soln would not be known.
    yactual = y(x);

    % Accumulate |GTE|_max and the x value at which it occurs.
    GTE = yactual - w;
    if abs(GTE) > maxabsGTE
        maxabsGTE = abs(GTE);
        xmaxabsGTE = x;
    end

    % Print one row of the results table.
    ip1 = i+1;
    fprintf(' %5d  %11.7f  %+1.4e  %+1.4e  %+1.4e  %+1.4e  %+1.4e\n', i+1, x, u1all(ip1+1), v1all(ip1+1), w, yactual, GTE);
    fprintf(OutputFile, ' %5d  %11.7f  %+1.4e  %+1.4e  %+1.4e  %+1.4e  %+1.4e\n', i+1, x, u1all(ip1+1), v1all(ip1+1), w, yactual, GTE);
end

% Print another horizontal line.
fprintf('%s\n','--------------------------------------------------------------------------------------');
fprintf(OutputFile, '%s\n','--------------------------------------------------------------------------------------');

% Print a conclusion statement containing |GTE|max, the x location at which it occurred, and
% the value of c used in the linear combination.
fprintf(' End of integration. |GTE|max = %1.4e at x = %4.4f. For linear combination, c = %4.4f \n\n',maxabsGTE, xmaxabsGTE, c);
fprintf(OutputFile, ' End of integration. |GTE|max = %1.4e at x = %4.4f. For linear combination, c = %4.4f \n\n',maxabsGTE, xmaxabsGTE, c);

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


% function for the RHS of ODE 1.     
function answer = f1(x, y1, y2)

answer = y2;

return
end


% function for the RHS of ODE 2.
function answer = f2(x, y1, y2)

answer = -y2*(1/(x-2)) + y1/(x-2)^2;

return
end


% function for the analytical soln. 
function answer = y(x)

answer = -4/(x-2);

return
end
