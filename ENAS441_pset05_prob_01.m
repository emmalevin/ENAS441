%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                                                                         %
%                     MATLAB Starter Code for Pset 5                      %
%                       ENAS 441/ENAS 748/MENG 441                        %
%                                                                         %
% The main purpose of this code is to set up the overall framework for    %
% solving a linear BVP using the finite difference method.  Details of    %
% the actual algorithm have been omitted, and some steps aren't even      %
% given as comments.  For example, you will have to insert code to        %
% populate the coefficient matrix and RHS vector for the linear system,   %
% as well as to do the LU Decomposition, Forward Solve, and Back Solve.   %
% Moreover, some variables have been set to random numbers.  Some print   %
% statements are missing.  The functions that produce p(x), q(x), and     %
% r(x) need updating, as does the function that produces the analytical   %
% solution.                                                               %
%                                                                         %
% AN IMPORTANT NOTE ABOUT ARRAYS:                                         %
%                                                                         %
% There are only four arrays (i.e., vectors or matrices) in this code.    %
% Please do not insert any additional ones, unless you are using them     %
% solely for plotting!  (See Handout 3.)  The reasons are the same as     %
% those given in the starter code for Pset 2.                             %
%                                                                         %
% Please take time to read the code thoroughly before modifying it.       %
%                                                                         %
% Developed by Beth Bennett for ENAS 441/ENAS 748/MENG 441.               %
%                                                                         %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function main

% Clear previous work.
clc;        % Clear the command window.
clear;      % Clear the workspace (i.e., clear all variables from memory).
close all;  % Close all previously opened figures or images.

% Open an output file.
OutputFile = fopen('ENAS441_pset05_prob01.txt','w');

% Print title to the screen and to the output file.
fprintf('\n OUTPUT FROM ENAS441_pset05_prob01.m \n\n');
fprintf(OutputFile, '\n OUTPUT FROM ENAS441_pset05_prob01.m \n\n');

% Initialize some variables.
a = 0.0;              % x value at which ODE integration will begin
b = 1.0;              % x value at which ODE integration will end
alpha = 2.0;          % y value at which ODE integration will begin
omega = 4.0;          % Neumann condition for dy/dx at which ODE will end

prompt = 'Please input the value of h.\n';
h = input(prompt);    % Approximate desired step size
N = floor ((b-a)/h + 0.1);  % Total number of steps to be taken
h = (b-a)/N;          % Actual step size so that integration ends at b

% Initialize some more variables.
Np1 = N+1;
subdiag = zeros(Np1,1);
maindiag = zeros(Np1,1);
superdiag = zeros(Np1,1);
w = zeros(Np1,1);

prompt = 'Please input the option (1 or 2) for the Neumann BC.\n  1 = 1st-order backward difference\n  2 = 2nd-order discretization\n';
BCoption = input(prompt);

% To the screen and to the output file, print the name of the method, the value of h,
% and how the Neumann BC will be treated.
fprintf(' \n We use Linear Finite differences to integrate a 2nd-order Linear ODE BVP.\n');
if BCoption == 1
    fprintf(' h = %3.3f and the Neumann BC will be treated as a 1st-order backward difference.\n\n', h);
else
    fprintf(' h = %3.3f and the Neumann BC will be treated as a 2nd-order discretization.\n\n', h);
end
fprintf(OutputFile, ' \n We use Linear Finite differences to integrate a 2nd-order Linear ODE BVP.\n');
if BCoption == 1
    fprintf(OutputFile, ' h = %3.3f and the Neumann BC will be treated as a 1st-order backward difference.\n\n', h);
else
    fprintf(OutputFile, ' h = %3.3f and the Neumann BC will be treated as a 2nd-order discretization.\n\n', h);
end

% Somewhere below, you will have to call the functions p, q, and r, which appear
% in the general form of a linear second-order ODE.

% Set the top row of the linear system
maindiag(1) = 1;
superdiag(1) = 0;
w(1) = 2;  % Stores RHS now and eventually w.

% Set the interior rows of the linear system. This information comes from the treatment
% of the ODE at the interior points (a < x < b)

x_i = a + h; % initialize x value for loop

for i = 1:N-1
    ip1 = i+1;
    subdiag(ip1) = (1+(h/2)*p(x_i));
    maindiag(ip1) = -(2+h^2*q(x_i));
    superdiag(ip1) = (1-(h/2)*p(x_i));
    w(ip1) = h^2*r(x_i);  % Stores RHS now and eventually w.

    x_i = x_i + h; % prepare new x value for next time in loop
end

% Set the bottom row of the linear system.  This information comes from the treatment
% of the BC at the right boundary (x=b). 
% Set conditionally on the way in which the user chose to assigne the BC
if BCoption == 1
    % solved using a 1st order backward difference 
    subdiag(Np1) = -1;
    maindiag(Np1) = 1;
    w(Np1) = h*omega;  % Stores RHS now and eventually w.
else
    % solved using a 2nd order centered difference and ghost point,
    % which was substituted into the discretized ODE.
    subdiag(Np1) = 2;
    maindiag(Np1) = -(2+h^2*q(b));
    w(Np1) = h^2*r(b) - 2*h*omega*(1-(h/2)*p(b));  % Stores RHS now and eventually w.
end

% Perform an LU Decomposition on the coefficient matrix.
[subdiag, maindiag, superdiag] = LUdecomp(Np1, subdiag, maindiag, superdiag);

% Perform a Forward Solve and a Back Solve.
[w] = FsolveBsolve(Np1, subdiag, maindiag, superdiag, w);

% Print the column headings for the results table.
fprintf('%6s%9s%12s%13s%15s\n', 'i', 'x', 'w', 'y', 'error');
fprintf(OutputFile, '%6s%9s%12s%13s%15s\n', 'i', 'x', 'w', 'y', 'error');

% Print a horizontal line below the column headings.
fprintf('%s\n','--------------------------------------------------------------');
fprintf(OutputFile, '%s\n','--------------------------------------------------------------');

% Prepare to print the information at x=a.
i = 0;
x = a;
yactual = alpha;
ip1 = i+1;
error = yactual - w(ip1);
maxabserror = abs(error);
xmaxabserror = x;

% Print the information at x=a.
fprintf(' %5d  %11.7f  %+1.4e  %+1.4e  %+1.4e\n', i, x, w(ip1), yactual, error);
fprintf(OutputFile, ' %5d  %11.7f  %+1.4e  %+1.4e  %+1.4e\n', i, x, w(ip1), yactual, error);

% Print the information at ALL other points, including x=b.
for i = 1:N
    x = x + h;

    % Calculate the analytical soln at x
    yactual = y(x);

    % Accumulate |e|_max and the x value at which it occurs.
    ip1 = i+1;
    error = yactual - w(ip1);
    if abs(error) > maxabserror
        maxabserror = abs(error);
        xmaxabserror = x;
    end

    % Print one row of the results table.
    fprintf(' %5d  %11.7f  %+1.4e  %+1.4e  %+1.4e\n', i, x, w(ip1), yactual, error);
    fprintf(OutputFile, ' %5d  %11.7f  %+1.4e  %+1.4e  %+1.4e\n', i, x, w(ip1), yactual, error);
end

% Print another horizontal line.
fprintf('%s\n','--------------------------------------------------------------');
fprintf(OutputFile, '%s\n','--------------------------------------------------------------');

% Print a conclusion statement containing the two things requested in
% the pset directions: |e|max and the x location at which it occurred.
fprintf(' End of integration. |e|max = %1.4e at x = %4.4f. \n\n',maxabserror, xmaxabserror);
fprintf(OutputFile, ' End of integration. |e|max = %1.4e at x = %4.4f. \n\n',maxabserror, xmaxabserror);

% Close the output file.
fclose(OutputFile);

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                                                                         %
% Given a nonsingular tridiagonal matrix A, this function performs        %
% an LU Decomposition.  Variables in the arg list have the following      %
% meanings.                                                               %
%                                                                         %
% Np1:    Size of the system (input)                                      %
% dt:     Entries 2:Np1   are A's subdiagonal    (input);                 %
%         Entries 2:Np1   are L's subdiagonal    (output)                 %
% eu:     Entries 1:Np1   are A's main diagonal  (input);                 %
%         Entries 1:Np1   are U's main diagonal  (output)                 %
% fv:     Entries 1:Np1-1 are A's superdiagonal  (input);                 %
%         Entries 1:Np1-1 are U's superdiagonal  (output)                 %
%                                                                         %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% algorithm from handout 20
function [dt,eu,fv] = LUdecomp(Np1, dt, eu, fv)

for ip1 = 2:Np1
    dt(ip1) = dt(ip1)/eu(ip1-1);
    eu(ip1) = eu(ip1)-dt(ip1)*fv(ip1-1);
end

return
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                                                                         %
% Given the LU Decomposition of a nonsingular tridiagonal matrix A        %
% along with a RHS vector, this function performs a Forward Solve         %
% followed by a Back Solve.  Variables in the arg list have the           %
% following meanings.                                                     %
%                                                                         %
% Np1:    Size of the system (input)                                      %
% dt:     Entries 2:Np1   are L's subdiagonal     (input)                 %
% eu:     Entries 1:Np1   are U's main diagonal   (input)                 %
% fv:     Entries 1:Np1-1 are U's superdiagonal   (input)                 %
% byw:    Entries 1:Np1   are the RHS vector      (input);                %
%         Entries 1:Np1   are the solution vector (output)                %
%                                                                         %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [byw] = FsolveBsolve(Np1, dt, eu, fv, byw)

% Forward Solve
for ip1 = 2:Np1
    byw(ip1) = byw(ip1) - dt(ip1)*byw(ip1-1);
end

% Back Solve
byw(Np1) = byw(Np1)/eu(Np1);
for ip1 = Np1-1:-1:1
    byw(ip1) = (byw(ip1) - fv(ip1)*byw(ip1+1))/eu(ip1);
end

return
end


% user-defined function for p(x)
function answer = p(x)

answer = -1/(x-2);

return
end

% user-defined function for q(x)

function answer = q(x)

answer = 1/(x-2)^2;

return
end

% user-defined function for r(x), which appears  

function answer = r(x)

answer = 0;

return
end

% user-defined function for the analytical soln. 

function answer = y(x)

answer = -4/(x-2);

return
end
