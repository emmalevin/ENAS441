
% this code solves a 2nd order nonlinear BVP via second-order finite
% differences and Newton's Method

function main

% Clear previous work.
clc;        % Clear the command window.
clear;      % Clear the workspace (i.e., clear all variables from memory).
close all;  % Close all previously opened figures or images.

% Open an output file.
OutputFile = fopen('ENAS441_pset05_prob02.txt','w');

% Print title to the screen and to the output file.
fprintf('\n OUTPUT FROM ENAS441_pset05_prob02.m \n\n');
fprintf(OutputFile, '\n OUTPUT FROM ENAS441_pset05_prob02.m \n\n');

% Initialize some variables.
a = 0.0;              % x value at which ODE integration will begin
b = 1.0;              % x value at which ODE integration will end
alpha = 4.0;          % y value at which ODE integration will begin
beta = 1.0;           % Neumann condition for dy/dx at which ODE will end
epsilon = 1.0e-5;     % Tolerance for Newton's method
check = 10.0*epsilon; % Quantity involved in the termination criterion for Newton
lmax = 100.0;         % maximum number of iterations for Newton's Method

prompt = 'Please input the value of h.\n';
h = input(prompt);    % Approximate desired step size
N = floor ((b-a)/h + 0.1);  % Total number of steps to be taken
h = (b-a)/N;          % Actual step size so that integration ends at b

% Initialize some more variables.
Np1 = N+1;
subdiag = zeros(Np1,1); % diagonal rows of the Jacobian Matrix
maindiag = zeros(Np1,1);
superdiag = zeros(Np1,1);
w = zeros(Np1,1);
delta_w = zeros(Np1,1);

fprintf(' \n We use Non-Linear Finite differences (and Newton''s Method) to integrate a 2nd-order Nonlinear ODE BVP. h = %3.3f \n', h);
fprintf(OutputFile, ' \n We use Non-Linear Finite differences (and Newton''s Method) to integrate a 2nd-order Nonlinear ODE BVP. h = %3.3f \n', h);

% Print the title and the column headings for the Newton results table.
fprintf('\n\n%30s\n\n%8s%12s%16s\n', 'NEWTON RESULTS', 'l+1', 's(l+1)', 'check');
fprintf(OutputFile, '\n\n%30s\n\n%8s%12s%16s\n', 'NEWTON RESULTS', 'l+1', 's(l+1)', 'check');

% Print a horizontal line below the column headings.
fprintf('%s\n','---------------------------------------------------');
fprintf(OutputFile, '%s\n','---------------------------------------------------');

% initiate iteration number 
iter = 0.0;

% guess initial w vector (4 different guesses)
%w = w + 2.5; 
%w = linspace(4,1,Np1);
%w = w - 20;
w = linspace(-20,-80,Np1);

while check >= epsilon

    % setting up operations for matrix multiplication
    % Set the top row of the linear system
    maindiag(1) = 1;
    superdiag(1) = 0;
    delta_w(1) = -1*(w(1) - alpha);  % Stores RHS now and eventually delta_w.

    % Set the interior rows of the linear system. This information comes from the treatment
    % of the ODE at the interior points (a < x < b)
    for i = 1:N-1
        ip1 = i+1;

        % computing Jacobian Matrix
        subdiag(ip1) = 1/h^2;
        maindiag(ip1) = main_diag_jac(w(ip1), h);
        superdiag(ip1) = 1/h^2;

        % computing F (multiplying by -1)
        delta_w(ip1) = -1*f_inner(w(ip1+1), w(ip1), w(ip1-1), h);  % Stores RHS now and eventually delta_w.

    end

    % set the bottom row of the linear system
    subdiag(Np1) = 0;
    maindiag(Np1) = 1;
    delta_w(Np1) = -1*(w(Np1) - beta);  % Stores RHS now and eventually w.


    % Perform an LU Decomposition on the coefficient matrix.
    [subdiag, maindiag, superdiag] = LUdecomp(Np1, subdiag, maindiag, superdiag);

    % Perform a Forward Solve and a Back Solve.
    [delta_w] = FsolveBsolve(Np1, subdiag, maindiag, superdiag, delta_w);
    
    % calculate new w vector
    w = w + delta_w;

    % calculate s(l+1)
    s = slp1(w(1), w(2), w(3), h);

    % calculate check criteria for old w vector 
    check = norm(w - (w-delta_w), Np1)/norm(w-delta_w, Np1);

    % Print one row of the Newton results table.
    fprintf(' %5d   %1.7e   %1.7e\n', iter+1, s, check);
    fprintf(OutputFile, ' %5d   %1.7e   %1.7e\n', iter+1, s, check);

    % calculate the number of iterations of Newton's Method we have gone through
    iter = iter + 1;

    % if lmax has been reached: print out warning and terminate all code
    if iter == lmax
        fprintf('\n\n Warning: maximum number of iterations has been reached. Try new inputs.\n\n');
        fprintf(OutputFile, '\n\n Warning: maximum number of iterations has been reached. Try new inputs.\n\n');
        return
    end 

end

% Print another horizontal line.
fprintf('%s\n','---------------------------------------------------');
fprintf(OutputFile, '%s\n','---------------------------------------------------');

% print a message saying that Newton has converged and the number of iterations that were required
fprintf(' Newton''s Method has converged after %4.4f iterations \n\n',iter);
fprintf(OutputFile, ' Newton''s Method has converged after %4.4f iterations \n\n',iter);

% Print the title and the column headings for the final results table
%for the final integration of the BVP.
fprintf('\n\n%49s\n\n%6s%14s%22s\n', ' NONLINEAR RESULTS for FINAL BVP INTEGRATION', 'i', 'x', 'w');
fprintf(OutputFile, '\n\n%49s\n\n%6s%14s%22s\n', ' NONLINEAR RESULTS for FINAL BVP INTEGRATION', 'i', 'x', 'w');

% Print another horizontal line.
fprintf('%s\n','---------------------------------------------------');
fprintf(OutputFile, '%s\n','---------------------------------------------------');

% variable for i=0
i = 0.0;
x = a;

% Print the information for i=0.
fprintf(' %5d       %1.7e        %+1.7e\n', i, x, w(1));
fprintf(OutputFile, ' %5d       %1.7e        %+1.7e\n', i, x, w(1));

for i = 1:N
    ip1 = i + 1;
    x = x+h;

    % Print table values for each i
    fprintf(' %5d       %1.7e        %+1.7e\n', i, x, w(ip1));
    fprintf(OutputFile, ' %5d       %1.7e        %+1.7e\n', i, x, w(ip1));
end

% Print another horizontal line.
fprintf('%s\n','---------------------------------------------------');
fprintf(OutputFile, '%s\n','---------------------------------------------------');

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


% user-defined function for the value of the main diagonal in the Jacobian 
% computed in 2a

function answer = main_diag_jac(w_i, h_space)

answer = -2/h_space^2 - 3*w_i;

return
end

% user-defined function for the values of the inner grid for F
% computed in 2a

function answer = f_inner(w_iplus, w_i, w_iminus, h_space)

answer = (w_iplus-2*w_i+w_iminus)/h_space^2 - (3/2)*w_i^2;

return
end

% user-defined function for the value of s(l+1)

function answer = slp1(w0, w1, w2, h_space)

answer = (-1.5*w0 + 2*w1 -.5*w2)/h_space;

return
end

% user-defined function for the Euclidean Norm

function answer = norm(v, Nplus1)

sum = 0;
for i = 1:Nplus1
    sum = sum + abs(v(i))^2;
end

answer = sqrt(sum);

return
end

