
% this code solves a hyperbolic PDE using the CTCS Method

function main

% Clear previous work.
clc;        % Clear the command window.
clear;      % Clear the workspace (i.e., clear all variables from memory).
close all;  % Close all previously opened figures or images.

% Open an output file.
OutputFile = fopen('ENAS441_pset09_prob01.txt','w');

% Print title to the screen and to the output file.
fprintf('\n OUTPUT FROM ENAS441_pset09_prob01.m \n\n');
fprintf(OutputFile, '\n OUTPUT FROM ENAS441_pset09_prob01.m \n\n');

% Initialize some variables.
xleft  = 0.0;                     % x value at left end of domain
xright = 1.0;                     % x value at right end of domain
deltax = 0.05;                    % Grid spacing
tinit = 0.0;                      % t value at which integration will start
tfinal = 5.0;                     % t value at which integration will end
stability_criteria = 10^6;        % criteria to determine if solution is unstable
maxabsU = 0.0;                    % |U|max (used in checking for instability)
maxabse = 0.0;                    % |e|max 
x_maxabse = 0.0;                  % x value at which |e|max occurs
t_maxabse = 0.0;                  % t value at which |e|max occurs

prompt = 'Please input the value of s.\n';
s = input(prompt);                % Ratio of deltat to deltax
deltat = s*deltax;                % Time step

% Initialize some more variables.
NX = floor ((xright-xleft)/deltax + 0.1); 
NXp1 = NX+1;
NT = floor ((tfinal - tinit)/deltat + 0.1); 
U_Np1 = zeros(NXp1,1); % Un+1 vector for CTCS method
U_N = zeros(NXp1,1);   % Un vector for CTCS method
U_Nm1 = zeros(NXp1,1); % Un-1 vector for CTCS method

% To the screen and to the output file, print the name of the method and some information
% about the problem, such as the type of PDE being solved, deltax, deltat, and s.
fprintf(' \n We use the CTCS Method with deltax = %3.3f, deltat = %3.6f, and s = %3.3f to integrate a hyperbolic PDE.\n\n', deltax,deltat,s);
fprintf(OutputFile, ' \n We use the CTCS Method with deltax = %3.3f, deltat = %3.6f, and s = %3.3f to integrate a hyperbolic PDE.\n\n', deltax,deltat,s);

% Print title of table 
fprintf('                                           FINAL RESULTS FOR 0≤X≤0.25    \n\n');
fprintf(OutputFile, '                                             FINAL RESULTS FOR 0≤X≤0.25    \n\n');

% Print the column headings for the results table.
fprintf('%5s%8s%15s%13s%13s%13s%13s%13s%13s%13s\n', 'n', 't', 'U(0.00,t)', 'U(0.05,t)', 'U(0.10,t)', 'U(0.15,t)', 'U(0.20,t)', 'U(0.25,t)', 'u(0.25,t)','|e|(0.25,t)');
fprintf(OutputFile, '%5s%8s%15s%13s%13s%13s%13s%13s%13s%13s\n', 'n', 't', 'U(0.00,t)', 'U(0.05,t)', 'U(0.10,t)', 'U(0.15,t)', 'U(0.20,t)', 'U(0.25,t)', 'u(0.25,t)','|e|(0.25,t)');

% Print a horizontal line below the column headings.
fprintf('%s\n','---------------------------------------------------------------------------------------------------------------------------');
fprintf(OutputFile, '%s\n','---------------------------------------------------------------------------------------------------------------------------');

% Prepare for the loop over the time levels.
n = 0;
told = tinit;

% Populate the U0 array with the IC data.
x = xleft - deltax;
for i = 0:NX
    ip1 = i+1;
    x = x + deltax;
    % 0 operations 
    U_Nm1(ip1) = f(x); % populating U0 as Un-1 to be used for loop
end

% determine |e| at x=0.25 and u(0.25,0)
u_25 = u(0.25,told);         % variable for u(0.25,t)
error_25 = u_25 - U_Nm1(6);  % calculating error at x=0.25
absError_25 = abs(error_25); % abs(error) at x=0.25

% determine max|e|, t, and x so far (0 now given that we are still using an IC)
% looping through U0 vector to find max error
x = xleft - deltax;
for i = 0:NX
    ip1 = i+1;
    x = x + deltax;

    error = u(x,told) - U_Nm1(ip1);
    if abs(error) > maxabse
        maxabse = abs(error);
        x_maxabse = x;
        t_maxabse = told;
    end
end

% Print the information for n=0.
fprintf(' %4d  %9.5f  %+1.4e  %+1.4e  %+1.4e  %+1.4e  %+1.4e  %+1.4e  %+1.4e  %1.4e\n', n, told, U_Nm1(1), U_Nm1(2), U_Nm1(3), U_Nm1(4), U_Nm1(5), U_Nm1(6), u_25, absError_25);
fprintf(OutputFile, ' %4d  %9.5f  %+1.4e  %+1.4e  %+1.4e  %+1.4e  %+1.4e  %+1.4e  %+1.4e  %1.4e\n', n, told, U_Nm1(1), U_Nm1(2), U_Nm1(3), U_Nm1(4), U_Nm1(5), U_Nm1(6), u_25, absError_25);

% set new time variables now that we are at n=1
n = n+1;
told = told+deltat;

%%%%%%%%%% Part a) treat Neumann IC with first-order forward diff %%%%%%%%%
% and use this information to populate the U1 (Un) vector

%{

% populate entries in Un (U1)
x = xleft;
U_N(1) = gL(told);     % LHS condition
    for i = 1:NX-1     % populate inner grid points
        ip1 = i+1;
        x = x + deltax;
        % update U(1) vector with first-order forward diff
        % 1 operation to populate Un (U1)
        U_N(ip1) = U_Nm1(ip1) + deltat*d(x);
    end
U_N(NXp1) = gR(told);  % RHS condition

%}

%%%%%%%%%%%%%%%%% Part b) treat Neumann IC with ghost point %%%%%%%%%%%%%%%
% and use this information to populate the U1 (Un) vector



% populate entries in Un (U1)
x = xleft;
% constants used to populate Un vector
const1 = s^2/2; % 2 operations 
const2 = 1-s^2; % 1 operation
U_N(1) = gL(told);     % LHS condition
    for i = 1:NX-1     % populate inner grid points
        ip1 = i+1;
        x = x + deltax;
        % update U(1) vector with ghost point
        % 3 operations per loop interval to populate Un (U1)
        U_N(ip1) = deltat*d(x) + const1*(U_Nm1(ip1-1)+U_Nm1(ip1+1)) + const2*U_Nm1(ip1);
    end
U_N(NXp1) = gR(told);  % RHS condition




%%%%%%%%%%%%%%%% Processes required for both parts a and b %%%%%%%%%%%%%%%
% including printing the U1 vector, calculating error, and setting up the loop

% determine |e| at x=0.25 and u(0.25,t(n=1))
u_25 = u(0.25,told);            % variable for u(0.25,t)
error_25 = u_25 - U_N(6);       % calculating error at x=0.25
absError_25 = abs(error_25);    % abs(error) at x=0.25

% determine max|e|, t, and x so far (0 now given that we are still using an IC)
% looping through U0 vector to find max error
x = xleft - deltax;
for i = 0:NX
    ip1 = i+1;
    x = x + deltax;

    error = u(x,told) - U_N(ip1);
    if abs(error) > maxabse
        maxabse = abs(error);
        x_maxabse = x;
        t_maxabse = told;
    end
end

% Print the information for n=1.
fprintf(' %4d  %9.5f  %+1.4e  %+1.4e  %+1.4e  %+1.4e  %+1.4e  %+1.4e  %+1.4e  %1.4e\n', n, told, U_N(1), U_N(2), U_N(3), U_N(4), U_N(5), U_N(6), u_25, absError_25);
fprintf(OutputFile, ' %4d  %9.5f  %+1.4e  %+1.4e  %+1.4e  %+1.4e  %+1.4e  %+1.4e  %+1.4e  %1.4e\n', n, told, U_N(1), U_N(2), U_N(3), U_N(4), U_N(5), U_N(6), u_25, absError_25);

% initialize n for loop of the remaining time intervals
n = n+1; % now n=2 and we can begin our loop for the remaining points
% constants used to populate Un vector
const1 = s^2; % 1 operation 
const2 = 2*(1-s^2); % 2 operations

%%%%%%%%%%%%%% Start the loop over the other time levels here %%%%%%%%%%%%%
for t = n:NT
    tnew = told + deltat;

    % Update entries in Unew.
    U_Np1(1) = gL(tnew);     % LHS condition
    for i = 1:NX-1
        ip1 = i+1;
        % update Un+1 vector from discretized PDE stencil
        % 3 operations per loop interval to update Un+1
        U_Np1(ip1) = const1*(U_N(ip1-1) + U_N(ip1+1)) + const2*U_N(ip1) -U_Nm1(ip1);
    end
    U_Np1(NXp1) = gR(tnew);  % RHS condition

    % check for instabilities, by determining if max(abs(Unew)) > threshold
    % first determine max(abs(Unew))
    for i = 1:NXp1
        if abs(U_Np1(i)) > maxabsU
            maxabsU = abs(U_Np1(i));
        end
    end

    % if the solution is unstable, stop the code and print a message to the user
    if maxabsU > stability_criteria
        fprintf('\n\n Warning: finite difference formulation is unstable. Try new input.\n\n');
        fprintf(OutputFile, '\n\n Warning: finite difference formulation is unstable. Try new input.\n\n');
        return
    end 

    % determine |e| at x=0.25 and u(0.25,tnew)
    u_25 = u(0.25,tnew);            % variable for u(0.25,t)
    error_25 = u_25 - U_Np1(6);     % calculating error at x=0.25
    absError_25 = abs(error_25);    % abs(error) at x=0.25

    % determine max|e|, t, and x so far (0 now given that we are still using an IC)
    % looping through U0 vector to find max error
    x = xleft - deltax;
    for i = 0:NX
        ip1 = i+1;
        x = x + deltax;

        error = u(x,tnew) - U_Np1(ip1);
        if abs(error) > maxabse
            maxabse = abs(error);
            x_maxabse = x;
            t_maxabse = tnew;
        end
    end

    % Print one row of the results table.
    fprintf(' %4d  %9.5f  %+1.4e  %+1.4e  %+1.4e  %+1.4e  %+1.4e  %+1.4e  %+1.4e  %1.4e\n', n, tnew, U_Np1(1), U_Np1(2), U_Np1(3), U_Np1(4), U_Np1(5), U_Np1(6), u_25, absError_25);
    fprintf(OutputFile, ' %4d  %9.5f  %+1.4e  %+1.4e  %+1.4e  %+1.4e  %+1.4e  %+1.4e  %+1.4e  %1.4e\n', n, tnew, U_Np1(1), U_Np1(2), U_Np1(3), U_Np1(4), U_Np1(5), U_Np1(6), u_25, absError_25);

    % Prepare for the next time through the loop
    % initialize new Un-1 and Un vectors
    for i = 1:NXp1
        U_Nm1(i) = U_N(i);
        U_N(i) = U_Np1(i);
    end
    told = tnew;
    n = n+1;
end

% Print another horizontal line.
fprintf('%s\n','---------------------------------------------------------------------------------------------------------------------------');
fprintf(OutputFile, '%s\n','---------------------------------------------------------------------------------------------------------------------------');

% Print ending information to user
fprintf('\n CTCS method has been implemented. |e|max = %+1.4e, and it occurs at t=%1.6f & x=%1.6f \n',maxabse, t_maxabse, x_maxabse);
fprintf(OutputFile, '\n CTCS method has been implemented. |e|max = %+1.4e, and it occurs at t=%1.6f & x=%1.6f \n',maxabse, t_maxabse, x_maxabse);

% print final results for U, u, and |e| at t=5 FOR PLOTTING PURPOSES
% I will also include this table in the final output I submit, just for completeness
% Print title of table 
fprintf('\n\n\n       FINAL RESULTS FOR U(x,5), u(x,5), and |e|(x,5)   \n\n');
fprintf(OutputFile, '\n\n\n       FINAL RESULTS FOR U(x,5), u(x,5), and |e|(x,5)    \n\n');

% Print the column headings for the results table.
fprintf('%5s%7s%13s%15s%16s\n', 'i', 'x', 'U(x,5)', 'u(x,5)', '|e|(x,5)');
fprintf(OutputFile, '%5s%7s%13s%15s%16s\n', 'i', 'x', 'U(x,5)', 'u(x,5)', '|e|(x,5)');

% Print a horizontal line below the column headings.
fprintf('%s\n','------------------------------------------------------------');
fprintf(OutputFile, '%s\n','------------------------------------------------------------');

% Print BC information for xLeft
error = gL(5) - U_Np1(1);
abs_error = abs(error);
fprintf(' %4d   %6.2f   %+1.4e    %+1.4e    %+1.4e\n', 0, xleft, U_Np1(1), gL(5), abs_error);
fprintf(OutputFile, ' %4d   %6.2f   %+1.4e    %+1.4e    %+1.4e\n', 0, xleft, U_Np1(1), gL(5), abs_error);

% print each row of the table
x = xleft;
for i = 1:NX-1
    ip1 = i + 1;
    x = x + deltax;
    error = u(x,5) - U_Np1(ip1);
    abs_error = abs(error);
    fprintf(' %4d   %6.2f   %+1.4e    %+1.4e    %+1.4e\n', i, x, U_Np1(ip1), u(x,5), abs_error);
    fprintf(OutputFile, ' %4d   %6.2f   %+1.4e    %+1.4e    %+1.4e\n', i, x, U_Np1(ip1), u(x,tnew), abs_error);
end

% Print BC information for xRight
error = gL(5) - U_Np1(NXp1);
abs_error = abs(error);
fprintf(' %4d   %6.2f   %+1.4e    %+1.4e    %+1.4e\n', NX, xright, U_Np1(NXp1), gR(5), abs_error);
fprintf(OutputFile, ' %4d   %6.2f   %+1.4e    %+1.4e    %+1.4e\n', NX, xright, U_Np1(NXp1), gR(5), abs_error);

% Print another horizontal line 
fprintf('%s\n','------------------------------------------------------------');
fprintf(OutputFile, '%s\n','------------------------------------------------------------');

% Close the output file.
fclose(OutputFile);

end


% user-defined function for the Dirichlet IC.
function answer = f(x)

angle = pi*x;
answer = 0.5*sin(angle);

return
end

% user-defined function for the Neumann IC.
function answer = d(x)

answer = 0.0;

return
end

% user-defined function for the Dirichlet BC at the left boundary.  
function answer = gL(t)

answer = 0.0;

return
end


%  user-defined function for the Dirichlet BC at the right boundary.
function answer = gR(t)

answer = 0.0;

return
end

% user-defined function for the analytical soln.  
function answer = u(x,t)

anglex = pi*x;
anglet = pi*t;
answer = 0.5*sin(anglex)*cos(anglet);

return
end
