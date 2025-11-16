
% this code solves a linear parabolic PDE using the Crank-Nicolson Method

function main

% Clear previous work.
clc;        % Clear the command window.
clear;      % Clear the workspace (i.e., clear all variables from memory).
close all;  % Close all previously opened figures or images.

% Open an output file.
OutputFile = fopen('ENAS441_pset08_prob01.txt','w');

% Print title to the screen and to the output file.
fprintf('\n OUTPUT FROM ENAS441_pset08_prob01.m \n\n');
fprintf(OutputFile, '\n OUTPUT FROM ENAS441_pset08_prob01.m \n\n');

% Initialize some variables.
NX = 20;
NXp1 = NX+1;
Uold = zeros(NXp1,1);
Unew = zeros(NXp1,1);
subdiag = zeros(NXp1,1);   % sub diagonal of the System Matrix
maindiag = zeros(NXp1,1);  % main diagonal of the System Matrix
superdiag = zeros(NXp1,1); % super diagonal of the System Matrix

% Initialize some more variables.
xleft  = 0.0;                   % x value at left end of domain
xright = 1.2;                   % x value at right end of domain
deltax = (xright-xleft)/NX;     % Grid spacing
tinit = 0.0;                    % t value at which integration will start
maxabsU = 0.0;                  % |U|max (used in checking for instability)
tss_criteria = 10^-6;           % criteria for determining if tss has been reached
check = 10*10^-6;               % determine criteria for tss at each interval of while loop
stability_criteria = 10^6;      % criteria of solution is stable
maxcheckU = 0.0;                % |Un+1 - Un|max (used for checking steady state)
difference = 0.0;               % variable used to compute the check criteria
tss = 2.35167052;               % tss real

prompt = 'Please input the value of r.\n';
r = input(prompt);                % Ratio of deltat to the square of deltax
deltat = r*deltax^2;              % Time step

% To the screen and to the output file, print the name of the method and some information
% about the problem, such as the type of PDE being solved, deltax, deltat, and r.
fprintf(' \n We use the Crank-Nicolson Method with deltax = %3.3f, deltat = %3.6f, and r = %3.3f to integrate a linear parabolic PDE.\n\n', deltax,deltat,r);
fprintf(OutputFile, ' \n We use the Crank-Nicolson Method with deltax = %3.3f, deltat = %3.6f, and r = %3.3f to integrate a linear parabolic PDE.\n\n', deltax,deltat,r);

% Print title of table 
fprintf('                                           FINAL RESULTS FOR 0≤X≤0.3    \n\n');
fprintf(OutputFile, '                                             FINAL RESULTS FOR 0≤X≤0.3    \n\n');

% Print the column headings for the results table.
fprintf('%5s%8s%15s%13s%13s%13s%13s%13s%13s%13s\n', 'n', 't', 'U(0.00,t)', 'U(0.06,t)', 'U(0.12,t)', 'U(0.18,t)', 'U(0.24,t)', 'U(0.30,t)', 'u(0.30,t)','|e|(0.3,t)');
fprintf(OutputFile, '%5s%8s%15s%13s%13s%13s%13s%13s%13s%13s\n', 'n', 't', 'U(0.00,t)', 'U(0.06,t)', 'U(0.12,t)', 'U(0.18,t)', 'U(0.24,t)', 'U(0.30,t)', 'u(0.30,t)','|e|(0.3,t)');

% Print a horizontal line below the column headings.
fprintf('%s\n','---------------------------------------------------------------------------------------------------------------------------');
fprintf(OutputFile, '%s\n','---------------------------------------------------------------------------------------------------------------------------');

% Prepare for the loop over the time levels.
n = 0;
told = tinit;

% Populate the Uold array with the IC data.
x = xleft - deltax;
for i = 0:NX
    ip1 = i+1;
    x = x + deltax;
    Uold(ip1) = f(x);
end

% determine |e| at x=.3 and u(.3,0)
u_3 = u(0.3,0);            % variable for u(.3,t)
error = u_3 - Uold(6);     % calculating error
absError = abs(error);     % abs(error)

% Print the information for n=0.
fprintf(' %4d  %9.5f  %+1.4e  %+1.4e  %+1.4e  %+1.4e  %+1.4e  %+1.4e  %+1.4e  %1.4e\n', n, told, Uold(1), Uold(2), Uold(3), Uold(4), Uold(5), Uold(6), u_3, absError);
fprintf(OutputFile, ' %4d  %9.5f  %+1.4e  %+1.4e  %+1.4e  %+1.4e  %+1.4e  %+1.4e  %+1.4e  %1.4e\n', n, told, Uold(1), Uold(2), Uold(3), Uold(4), Uold(5), Uold(6), u_3, absError);

% constants for tridiagonal matrix
sub_sup_const = -r/2;
main_diag_const = 1+r;

% initialize variables of our matrix operator and perform the initial LUdecomp
% setting up operations for matrix multiplication
% Set the top row of the linear system
maindiag(1) = 1;
superdiag(1) = 0;

    % Set the interior rows of the linear system (from HO 31 page 2)
    for i = 1:NX-1
        ip1 = i+1;
        % computing system matrix (based on C-N method)
        subdiag(ip1) = sub_sup_const;
        maindiag(ip1) = main_diag_const;
        superdiag(ip1) = sub_sup_const;
    end

% set the bottom row of the linear system
subdiag(NXp1) = 0;
maindiag(NXp1) = 1;

% Perform an LU Decomposition on the coefficient matrix.
[subdiag, maindiag, superdiag] = LUdecomp(NXp1, subdiag, maindiag, superdiag);

% constants for filling the RHS
const1 = r/2;
const2 = 1-r;

% Start the loop over the time levels here.
while check >= tss_criteria
    tnew = told + deltat;

    % setting up RHS and eventually Unew
    Unew(1) = gL(tnew);  % Stores RHS now and eventually Unew.

    % Set the interior rows of the RHS (from HO 31 pg 2)
    for i = 1:NX-1
        ip1 = i+1;
        % Stores RHS now and eventually Unew.
        Unew(ip1) = const1*(Uold(ip1-1) + Uold(ip1+1)) + const2*Uold(ip1); 
    end

    % set the bottom row of the linear system
    Unew(NXp1) = gR(tnew);  % Stores RHS now and eventually Unew

    % Perform a Forward Solve and a Back Solve.
    [Unew] = FsolveBsolve(NXp1, subdiag, maindiag, superdiag, Unew);

    % check for instabilities, by determining if max(abs(Unew)) > threshold
    % first determine max(abs(Unew))
    for i = 1:NXp1
        if abs(Unew(i)) > maxabsU
            maxabsU = abs(Unew(i));
        end
    end

    % if the solution is unstable, stop the code and print a message to the user
    if maxabsU > stability_criteria
        fprintf('\n\n Warning: finite difference formulation is unstable. Try new input.\n\n');
        fprintf(OutputFile, '\n\n Warning: finite difference formulation is unstable. Try new input.\n\n');
        return
    end 

    % determine |e| at x=.3 and u(.3,t)
    u_3 = u(0.3,tnew);         % calculate u(.3,t)
    error = u_3 - Unew(6);     % calculating error
    absError = abs(error);     % abs(error)

    % Print one row of the results table.
    fprintf(' %4d  %9.5f  %+1.4e  %+1.4e  %+1.4e  %+1.4e  %+1.4e  %+1.4e  %+1.4e  %1.4e\n', n+1, tnew, Unew(1), Unew(2), Unew(3), Unew(4), Unew(5), Unew(6),u_3, absError);
    fprintf(OutputFile, ' %4d  %9.5f  %+1.4e  %+1.4e  %+1.4e  %+1.4e  %+1.4e  %+1.4e  %+1.4e  %1.4e\n', n+1, tnew, Unew(1), Unew(2), Unew(3), Unew(4), Unew(5), Unew(6),u_3, absError);

    % calculate check criteria to see if we have reached the steady state time threshold
    % calculate maximum check value of U vector to determine if loop continues
    maxcheckU = 0.0;
    for i = 1:NXp1
        difference = Unew(i) - Uold(i);
        if abs(difference) > maxcheckU
            maxcheckU = abs(difference);
        end
    end
    % find the check criteria for the U vector, which will be used to
    % determine if we continue the loop
    check = maxcheckU; 

    % Prepare for the next time through the loop.
    told = tnew;
    for i = 1:NXp1
        Uold(i) = Unew(i);
    end
    n = n+1;
end

% Print another horizontal line.
fprintf('%s\n','---------------------------------------------------------------------------------------------------------------------------');
fprintf(OutputFile, '%s\n','---------------------------------------------------------------------------------------------------------------------------');

% Print ending information to user
fprintf(' Crank-Nicolson method has reached a numerical steady state with tss,num = %.5f\n',told);
fprintf(OutputFile, ' Crank-Nicolson method has reached a numerical steady state with tss,num = %.5f\n',told);

% print final results for U at tss,num and u_ss(x), FOR PLOTTING PURPOSES
% I will also include this table in the final output I submit, just for completeness
% Print title of table 
fprintf('\n\n\n       FINAL RESULTS FOR U_ss_num and u_ss    \n\n');
fprintf(OutputFile, '\n\n\n       FINAL RESULTS FOR U_ss_num and u_ss    \n\n');

% Print the column headings for the results table.
fprintf('%5s%7s%17s%13s\n', 'i', 'x', 'U(x,t_ss_num)', 'u(x,t_ss)');
fprintf(OutputFile, '%5s%7s%17s%13s\n', 'i', 'x', 'U(x,t_ss_num)', 'u(x,t_ss)');

% Print a horizontal line below the column headings.
fprintf('%s\n','----------------------------------------------------');
fprintf(OutputFile, '%s\n','----------------------------------------------------');

% Print BC information for xLeft
i = 0;
x = xleft;
fprintf(' %4d   %6.2f   %+1.4e    %+1.4e\n', i, x, Uold(1), gL(told));
fprintf(OutputFile, ' %4d   %6.2f   %+1.4e    %+1.4e\n', i, x, Uold(1), gL(told));

% print each row of the table
for i = 1:NX-1
    ip1 = i + 1;
    x = x + deltax;

    fprintf(' %4d   %6.2f   %+1.4e    %+1.4e\n', i, x, Uold(ip1), u(x,tss));
    fprintf(OutputFile, ' %4d   %6.2f   %+1.4e    %+1.4e\n', i, x, Uold(ip1), u(x,tss));
end

% Print BC information for xRight
i = i + 1;
x = xright;
fprintf(' %4d   %6.2f   %+1.4e    %+1.4e\n', i, x, Uold(NXp1), gR(told));
fprintf(OutputFile, ' %4d   %6.2f   %+1.4e    %+1.4e\n', i, x, Uold(NXp1), gR(told));

% Print another horizontal line 
fprintf('%s\n','----------------------------------------------------');
fprintf(OutputFile, '%s\n','----------------------------------------------------');

% Close the output file.
fclose(OutputFile);

end

% FUNCTIONS

% user-defined function for the Dirichlet IC.
function answer = f(x)

angle = (pi*x)/1.2;
answer = 10*sin(angle);

return
end


% user-defined function for the Dirichlet BC at the left boundary.  
function answer = gL(t)

answer = 0;

return
end


%  user-defined function for the Dirichlet BC at the right boundary.
function answer = gR(t)

answer = 0;

return
end

% user-defined function for the analytical soln.  
function answer = u(x,t)

A = 10;
B = pi/1.2;
var1 = B*x;
var2 = -B^2*t;
answer = A*sin(var1)*exp(var2);

return
end

% Given a nonsingular tridiagonal matrix A, this function performs 
% an LU Decomposition. 
% algorithm from handout 20
function [dt,eu,fv] = LUdecomp(Np1, dt, eu, fv)

for ip1 = 2:Np1
    dt(ip1) = dt(ip1)/eu(ip1-1);
    eu(ip1) = eu(ip1)-dt(ip1)*fv(ip1-1);
end

return
end

% Given the LU Decomposition of a nonsingular tridiagonal matrix A        
% along with a RHS vector, this function performs a Forward Solve        
% followed by a Back Solve. 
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
