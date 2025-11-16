
% this code solves a linear elliptic PDE using 2nd order centered differences on a uniform grid

function main

% Clear previous work.
clc;        % Clear the command window.
clear;      % Clear the workspace (i.e., clear all variables from memory).
close all;  % Close all previously opened figures or images.

% Open an output file.
OutputFile = fopen('ENAS441_pset10.txt','w');

% Print title to the screen and to the output file.
fprintf('\n OUTPUT FROM ENAS441_pset10.m \n\n');
fprintf(OutputFile, '\n OUTPUT FROM ENAS441_pset10.m \n\n');

% Initialize some variables.
xleft   = 0.0;                             % x value at left boundary of domain
xright  = 1.0;                             % x value at right boundary of domain
ybottom = 0.0;                             % y value at bottom boundary of domain
ytop    = 1.0;                             % y value at top boundary of domain
epsilon = 10^-12;                          % Tolerance for linear system solver
check = 10.0*epsilon;                      % Quantity involved in the termination criterion
check_sub = 10.0*epsilon;                  % variable used to compute check
kmax = 30000;                              % maximum number of iterations

prompt = 'Please input the value of h = delta x = delta y.\n';
h = input(prompt);                         % Approximate desired spacing in x and y directions
NX = floor((xright-xleft)/h + 0.1);        % Total number of intervals in x direction
h = (xright-xleft)/NX;                     % Actual spacing in x and y directions
NXp1 = NX + 1;                             % Useful variable for loops
NY = NX;                                   % Assume that the computational domain is a square
NYp1 = NXp1;                               % Useful variable for loops

% Initialize some more variables.
Uold = zeros(NXp1,NYp1);
Unew = zeros(NXp1,NYp1);
hsqRHS = zeros(NXp1,NYp1);

% To the screen and to the output file, print the name of the method and some information
% about the problem, such as the type of PDE being solved, the extents of the computational
% domain, and h.
fprintf(' \n We use 2nd order centered differences on a uniform grid to integrate a linear elliptic PDE.');
fprintf(' \n Computational domain: %3.3f≤x≤%3.3f and %3.3f≤y≤%3.3f, and deltax = deltay = h = %3.3f \n\n', xleft,xright,ybottom,ytop,h);

fprintf(OutputFile, ' \n We use 2nd order centered differences on a uniform grid to integrate a linear elliptic PDE.');
fprintf(OutputFile, ' \n Computational domain: %3.3f≤x≤%3.3f and %3.3f≤y≤%3.3f, and deltax = deltay = h = %3.3f \n\n', xleft,xright,ybottom,ytop,h);

% Print the column headings for the results table.
fprintf('%6s%12s%23s%10s\n', 'iter', '|e|max', 'Location of |e|max', 'check');
fprintf(OutputFile, '%6s%12s%23s%10s\n', 'iter', '|e|max', 'Location of |e|max', 'check');

% Print a horizontal line below the column headings.
fprintf('%s\n','-------------------------------------------------------');
fprintf(OutputFile, '%s\n','-------------------------------------------------------');

% Prepare for the iteration loop.
iter = 0;

% Populate the Uold and Unew arrays with the BC data along the boundaries.
x = xleft - h;
for ip1 = 1:NXp1
    x = x + h;
    Uold(ip1,1) = gB(x);
    Unew(ip1,1) = Uold(ip1,1);
    Uold(ip1,NYp1) = gT(x);
    Unew(ip1,NYp1) = Uold(ip1,NYp1);
end
y = ybottom;
for jp1 = 2:NY
    y = y + h;
    Uold(1,jp1) = gL(y);
    Unew(1,jp1) = Uold(1,jp1);
    Uold(NXp1,jp1) = gR(y);
    Unew(NXp1,jp1) = Uold(NXp1,jp1);
end

% Populate the Uold array with initial guess data at the interior points
% and populate hsqRHS array with appropriate values of h^2*fi,j
y = ybottom;
for j = 2:NY
    y = y + h;
    x = xleft;
    for i = 2:NX
        x = x + h;
        Uold(i,j) = 1;
        hsqRHS(i,j) = (h^2)*RHSofPDE(x,y);
    end
end

% iteration loop starts here.
while check >= epsilon
    % Update entries in Unew using loops over i and j 

    %%%%%%%%%%%%%%%%%%%%%%%% Part a) Point-Jacobi %%%%%%%%%%%%%%%%%%%%%%%%%
    
    %{
    
    for j = 2:NY
        for i = 2:NX
            Unew(i,j) = .25*(Uold(i,j-1)+Uold(i-1,j)+Uold(i+1,j)+Uold(i,j+1)-hsqRHS(i,j));
        end
    end
    
    %}

    %%%%%%%%%%%%%%%%%%%%%% Part b) Point-Gauss-Seidel %%%%%%%%%%%%%%%%%%%%%
    
   

    for j = 2:NY
        for i = 2:NX
            Unew(i,j) = .25*(Unew(i,j-1)+Unew(i-1,j)+Uold(i+1,j)+Uold(i,j+1)-hsqRHS(i,j));
        end
    end

   

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    % 1 - Determine |e|max and its location
    % Only looping through interior grid points because I know that BCs are
    % set and |e| is 0 at these locations. 
    % 2 - Also calculate check 
    emax = 0.0;
    xemax = xleft;
    yemax = ybottom;

    check = 10.0*epsilon;
    check_max = 0.0; % variable used to compute check for entire array
    check_sub = 10.0*epsilon; % variable used to compute check

    y = ybottom;
    for j = 2:NY
        y = y + h;
        x = xleft;
        for i = 2:NX
            x = x + h;

            error = u(x,y) - Unew(i,j);
            if abs(error) > emax
                emax = abs(error);
                xemax = x;
                yemax = y;
            end

            check_sub = Unew(i,j) - Uold(i,j);
            if abs(check_sub) > check_max
                check_max = abs(check_sub);
            end

        end
    end
    % Calculate check.
    check = check_max;

    % Print one row of the results table.
    fprintf(' %5d    %1.4e    (%6.4f, %6.4f)    %1.4e\n', iter+1, emax, xemax, yemax, check);
    fprintf(OutputFile, ' %5d    %1.4e    (%6.4f, %6.4f)    %1.4e\n', iter+1, emax, xemax, yemax, check);

    % Prepare for the next time through the loop.
    for j = 2:NY
        for i = 2:NX
            Uold(i,j) = Unew(i,j);
        end
    end

    iter = iter + 1;

    % If method fails to converge in kmax iters, stop method and print message to user
    if iter > kmax
        fprintf('\n\n Warning: Method failed to converge in %d iterations. Try new input.\n\n', kmax);
        fprintf(OutputFile, '\n\n Warning: Method failed to converge in %d iterations. Try new input.\n\n', kmax);
        return
    end 
end

% Print another horizontal line.
fprintf('%s\n','-------------------------------------------------------');
fprintf(OutputFile, '%s\n','-------------------------------------------------------');

% Print ending information to user
fprintf('\n Method has been successfully implemented after %d iterations. |e|max_final = %+1.4e \n',iter, emax);
fprintf(OutputFile, '\n Method has been successfully implemented after %d iterations. |e|max_final = %+1.4e \n',iter, emax);


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% print final results for U, u, and |e| at x=.4 FOR PLOTTING PURPOSES
% I will also include this table in the final output I submit, just for completeness

% to find what i index occurs at x=.4
index = floor((0.4-xleft)/h + 0.1) + 1; % add 1 bc of matlab formatting

% Print title of table 
fprintf('\n\n\n     FINAL RESULTS FOR U(.4,y), u(.4,y), and |e|(.4,y)   \n\n');
fprintf(OutputFile, '\n\n\n     FINAL RESULTS FOR U(.4,y), u(.4,y), and |e|(.4,y)    \n\n');

% Print the column headings for the results table.
fprintf('%5s%7s%13s%15s%16s\n', 'j', 'y', 'U(.4,y)', 'u(.4,y)', '|e|(.4,y)');
fprintf(OutputFile, '%5s%7s%13s%15s%16s\n', 'j', 'y', 'U(.4,y)', 'u(.4,y)', '|e|(.4,y)');

% Print a horizontal line below the column headings.
fprintf('%s\n','------------------------------------------------------------');
fprintf(OutputFile, '%s\n','------------------------------------------------------------');

% Print bottom information
u_4_bottom = gB(.4);
U_4_bottom = Unew(index,1);
error = u_4_bottom - U_4_bottom;
abs_error = abs(error);
fprintf(' %4d   %6.2f   %+1.4e    %+1.4e    %+1.4e\n', 0, ybottom, U_4_bottom, u_4_bottom, abs_error);
fprintf(OutputFile, ' %4d   %6.2f   %+1.4e    %+1.4e    %+1.4e\n', 0, ybottom, U_4_bottom, u_4_bottom, abs_error);

% print each row of the table
y = ybottom;
for jp1 = 2:NY
    y = y + h;
    u_4_point = u(.4,y);
    U_4_point = Unew(index,jp1);
    error = u_4_point - U_4_point;
    abs_error = abs(error);
    fprintf(' %4d   %6.2f   %+1.4e    %+1.4e    %+1.4e\n', jp1-1, y, U_4_point, u_4_point, abs_error);
    fprintf(OutputFile, ' %4d   %6.2f   %+1.4e    %+1.4e    %+1.4e\n', jp1-1, y, U_4_point, u_4_point, abs_error);

end

% Print top information
u_4_top = gT(.4);
U_4_top = Unew(index,NYp1);
error = u_4_top - U_4_top;
abs_error = abs(error);
fprintf(' %4d   %6.2f   %+1.4e    %+1.4e    %+1.4e\n', NY, ytop, U_4_top, u_4_top, abs_error);
fprintf(OutputFile, ' %4d   %6.2f   %+1.4e    %+1.4e    %+1.4e\n', NY, ytop, U_4_top, u_4_top, abs_error);

% Print another horizontal line 
fprintf('%s\n','------------------------------------------------------------');
fprintf(OutputFile, '%s\n','------------------------------------------------------------');

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Close the output file.
fclose(OutputFile);

end


% user-defined function for the Dirichlet IC at the bottom boundary
function answer = gB(x)

var = -x;
answer = exp(var);

return
end

% user-defined function for the Dirichlet IC at the top boundary
function answer = gT(x)

var = -(x+1);
answer = exp(var);

return
end

% user-defined function for the Dirichlet BC at the left boundary
function answer = gL(y)

var = -y;
answer = exp(var);

return
end


% user-defined function for the Dirichlet BC at the right boundary
function answer = gR(y)

var = -(y+1);
answer = exp(var);

return
end

% user-defined function for the RHS of the PDE
function answer = RHSofPDE(x,y)

var = -(x+y);
answer = 2*exp(var);

return
end

% user-defined function for the analytical soln
function answer = u(x,y)

var = -(x+y);
answer = exp(var);

return
end
