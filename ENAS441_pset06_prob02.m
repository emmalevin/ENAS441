
% this code solves a 2nd order nonlinear BVP via finite differences 
% with Newton's Method and adaptive grid refinement with a 
% variable number of points

function main

% Clear previous work.
clc;        % Clear the command window.
clear;      % Clear the workspace (i.e., clear all variables from memory).
close all;  % Close all previously opened figures or images.

% Open an output file.
OutputFile = fopen('ENAS441_pset06_prob02.txt','w');

% Print title to the screen and to the output file.
fprintf('\n OUTPUT FROM ENAS441_pset06_prob02.m \n\n');
fprintf(OutputFile, '\n OUTPUT FROM ENAS441_pset06_prob02.m \n\n');

% Initialize some variables.
a = 0.0;              % x value at which ODE integration will begin
b = 1.0;              % x value at which ODE integration will end
alpha = tanh(-5);     % y value at which ODE integration will begin
beta = tanh(5);       % y value at which ODE integration will end
epsilon = 1.0e-5;     % Tolerance for Newton's method
check = 10.0*epsilon; % Quantity involved in the Newton termination criterion
lmax = 100;           % maximum number of iterations for Newton's Method
nmax = 1000;          % maximum number of points on the adaptive grid
epsilongrid = 0.05;   % epsilonmax criteria for the adaptive grid
G = 0;                % initializing the grid number

prompt = ' Please input the value of h.\n';
h = input(prompt);    % Approximate desired step size
N = floor ((b-a)/h + 0.1);  % Total number of steps to be taken
h = (b-a)/N;          % Actual step size so that integration ends at b

% initialize arrays of length Nmax
w = zeros(nmax,1);         % w vector for values computed by method
dx = zeros(nmax,1);        % dx vector for grid spacing between points
x = zeros(nmax,1);         % x vector for x values
NeedNewPt = zeros(nmax,1); % logical array for point addition
subdiag = zeros(nmax,1);   % sub diagonal of the Jacobian Matrix
maindiag = zeros(nmax,1);  % main diagonal of the Jacobian Matrix
superdiag = zeros(nmax,1); % super diagonal of the Jacobian Matrix
delta_w = zeros(nmax,1);   % and will later become a vector of Ci,i+1

% initialize initial x values (uniformly spaced grid) and 
% initialize guess for w(0) vector by linearly interpolating BCs
% fill initial dx vector with initial h value of uniformly spaced grid
x(1) = a;
w(1) = alpha;
for i = 1:N
    ip1 = i + 1;
    x(ip1) = x(i) + h;
    w(ip1) = ((beta-alpha)/(b-a))*(x(ip1)-a) + alpha; % point-slope form
    dx(i) = h; % set grid spacing to be initially uniform 
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Newton's method for the initial grid
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% number of points, which will be used in Newton's Method
Np1 = N+1;
% initiate iteration number 
iter = 0;

% Print some information about the numerical method
fprintf([' \n We use Non-Linear Finite differences (and Newton''s Method) to integrate a ']); ...
fprintf(['\n 2nd-order Nonlinear ODE BVP with a uniform grid. hinitial = %3.3f and Ninitial = %d \n'], h, N);
fprintf(OutputFile, [' \n We use Non-Linear Finite differences (and Newton''s Method) to integrate a ']); ...
fprintf(OutputFile, ['\n 2nd-order Nonlinear ODE BVP with a uniform grid. hinitial = %3.3f and Ninitial = %d \n'], h, N);

% Print the title and the column headings for the Newton results table.
fprintf('\n\n\n\n %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% GRID #0 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%\n');
fprintf(OutputFile, '\n\n\n\n %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% GRID #0 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%\n');
fprintf('\n%30s\n%8s%16s\n', ' NEWTON RESULTS FOR INITIAL GRID (GRID #0)', 'l+1', 'check');
fprintf(OutputFile, '\n%30s\n%8s%16s\n', ' NEWTON RESULTS FOR INTIIAL GRID (GRID #0)', 'l+1', 'check');

% Print a horizontal line below the column headings.
fprintf('%s\n',' ----------------------------------------');
fprintf(OutputFile, '%s\n',' ----------------------------------------');

% condition to continue Newton's Method (ensuring check variable remains
% above the threshold epsilon value declared above)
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

        % computing Jacobian Matrix (based on given BVP ODE)
        subdiag(ip1) = (1/h^2) - (10/h)*w(ip1);
        maindiag(ip1) = (-2/h^2) + (10/h)*w(ip1+1) - (10/h)*w(ip1-1);
        superdiag(ip1) = (1/h^2) + (10/h)*w(ip1);

        % computing F (multiplying by -1), based on the given BVP ODE
        % Stores RHS now and eventually delta_w.
        delta_w(ip1) = -1*((w(ip1+1) - 2*w(ip1) + w(ip1-1))/h^2 + (10*w(ip1)/h)*(w(ip1+1)- w(ip1-1))); 
    end

    % set the bottom row of the linear system
    subdiag(Np1) = 0;
    maindiag(Np1) = 1;
    delta_w(Np1) = -1*(w(Np1) - beta);  % Stores RHS now and eventually w.

    % Perform an LU Decomposition on the coefficient matrix.
    [subdiag, maindiag, superdiag] = LUdecomp(Np1, subdiag, maindiag, superdiag);

    % Perform a Forward Solve and a Back Solve.
    [delta_w] = FsolveBsolve(Np1, subdiag, maindiag, superdiag, delta_w);
    
    % denominator for check criteria
    denom = norm(w, Np1);

    % calculate new w vector
    for i = 1:Np1
        w(i) = w(i) + delta_w(i);
    end 

    % calculate check criteria for old w vector, which will determine if 
    % we complete another iteration of Newton's Method
    numerator = norm(delta_w, Np1);
    check = numerator/denom;

    % Print one row of the Newton results table.
    fprintf(' %6d         %1.7e\n', iter+1, check);
    fprintf(OutputFile, ' %5d         %1.7e\n', iter+1, check);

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
fprintf('%s\n',' ----------------------------------------');
fprintf(OutputFile, '%s\n',' ----------------------------------------');

% print a message saying that Newton has converged and the number of iterations that were required
fprintf(' Newton''s Method has converged after %d iterations',iter);
fprintf(OutputFile, ' Newton''s Method has converged after %d iterations',iter);

% initialize error and max error values 
error = alpha - w(1);
maxabsError = 0.0;
xmaxabsError = a;

% Loop to find max error and location
for i = 0:N-1
    ip1 = i+1;

    % Calculate the analytical soln at x.
    yactual = y(x(ip1));

    % Accumulate |error|_max and the x value at which it occurs.
    error = yactual - w(ip1);
    if abs(error) > maxabsError
        maxabsError = abs(error);
        xmaxabsError = x(ip1);
    end
end

% Print a conclusion statement containing |e|max and the x location at which it occurred
fprintf(' \n |error|max = %1.4e at x = %4.4f', maxabsError, xmaxabsError);
fprintf(OutputFile, ' \n |error|max = %1.4e at x = %4.4f', maxabsError, xmaxabsError);

% printing final BVP IVP information for the initial grid
% Print the title and the column headings for the results table
% for the final integration of the BVP with the initial  grid.
fprintf(' \n\n              FINAL BVP INTEGRATION RESULTS FOR GRID #0');
fprintf('\n     i            x                    dx                    w\n');
fprintf(OutputFile, ' \n\n              FINAL BVP INTEGRATION RESULTS FOR GRID #0');
fprintf(OutputFile, '\n     i            x                    dx                    w\n');

% Print another horizontal line.
fprintf('%s\n','--------------------------------------------------------------------------');
fprintf(OutputFile, '%s\n','--------------------------------------------------------------------------');

% variable for i=0
i = 0;

% Print the information for i=0.
fprintf(' %5d       %1.7e        %1.7e       %1.7e\n', i, x(1), dx(1), w(1));
fprintf(OutputFile, ' %5d       %1.7e        %1.7e       %1.7e\n', i, x(1), dx(1), w(1));

for i = 1:N
    ip1 = i + 1;

    % Print table values for each i
    fprintf(' %5d       %1.7e        %1.7e       %+1.7e\n', i, x(ip1), dx(ip1), w(ip1));
    fprintf(OutputFile, ' %5d       %1.7e        %+1.7e       %+1.7e\n', i, x(ip1), dx(ip1), w(ip1));
end

% Print another horizontal line.
fprintf('%s\n','--------------------------------------------------------------------------');
fprintf(OutputFile, '%s\n','--------------------------------------------------------------------------');

% computing each Ci,i+1 and Cequi (also computing the max Ci,i+1, which
% will be used to determine if we need to create another grid)
Ci_max = 0.0;
sum = 0.0;
for i = 0:N-1
    ip1 = i+1;

    % computing Ci,i+1 based on the Pythag. Theorem formula from class
    % rewriting vector as a vector of all Ci,i+1 values
    delta_w(ip1) = ((dx(ip1))^2 + (w(ip1+1)-w(ip1))^2)^.5;

    % finding max value of Ci,i+1 to determine if we need a new grid
    if delta_w(ip1) > Ci_max
        Ci_max = delta_w(ip1);
    end 

    % finding sum of all Ci,i+1 to calculate Cequi
    sum = sum + delta_w(ip1);
end
Cequi = sum/N;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Adaptive gridding
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% set thesholds to create a new grid
while Ci_max >= (1+epsilongrid)*Cequi && N < nmax 

    % ---------------------------------------------------------------------------------------
    % adding new points to the grid
    newPoints = 0;
    newPoints2 = 0;
    % determine if each new interval needs a new point and 
    % calculate the total number of new points that needs to be added
    for i = 0:N-1
        ip1 = i + 1;
        % finding max value of Ci,i+1 to determine if we need a new point
        if delta_w(ip1) >= (1+epsilongrid)*Cequi
            NeedNewPt(ip1) = 1;

            % number of new points added to grid
            newPoints = newPoints + 1;
            newPoints2 = newPoints2 + 1;
        end 
    end

    % if it exceeds Nmax, break out of the while loop, and print a warning message 
    % before printing the converged solution on the final grid that did not exceed 1000 points.
    if N + newPoints > nmax
        % Print warning message
        fprintf('\n\nWARNING: code wants to exceed 1,000 points for adaptive grid. Code will no longer add points.');
        fprintf(OutputFile, '\n\nWARNING: code wants to exceed 1,000 points for adaptive grid. Code will no longer add points.');
        break
    end

    % add points to x array and update dx array, linearly interpolating points
    % sweeping through the arrays backwards to effectively update points
    for i = N+1:-1:2
        if newPoints > 0

            % shifting points according to how many additional points we must add
            x(i+newPoints) = x(i);
            w(i+newPoints) = w(i);
            dx(i+newPoints-1) = dx(i-1);
            % because dx is at the interval between points, subtract 1 from index

            % dividing x intervals and adjusting dx accordingly if we need
            % to add a new point in this particular interval
            if NeedNewPt(i-1) == 1
                x(i+newPoints-1) = (x(i)+x(i-1))/2;
                w(i+newPoints-1) = (w(i)+w(i-1))/2;
                dx(i+newPoints-1) = dx(i+newPoints-1)/2; 
                dx(i+newPoints-2) = dx(i+newPoints-1); 

                newPoints = newPoints - 1;
            end
        end  
    end

    % update N for new grid
    N = N + newPoints2;

    % calculating the minimum grid spacing
    deltax_min = b-a;
    for i = 1:N-1
        if dx(i) < deltax_min
            deltax_min = dx(i);
        end
    end
    % calculate points needed for an equispaced grid with deltax_min
    equi = floor ((b-a)/deltax_min + 0.1);
   
    % print current number of grid points, smallest spacing in current grid, and the 
    % number of point that would have been present in an equispaced grid (spacing is equal to ∆xmin)
    fprintf('\n\n\n\n %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% GRID #%d %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%\n', G+1);
    fprintf(OutputFile, '\n\n\n\n %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% GRID #%d %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%\n', G+1);
    fprintf('\n Current grid points = %d, smallest spacing in current grid = %1.5e, points in such equispaced grid = %d\n', N+1, deltax_min, equi);
    fprintf(OutputFile, '\n Current grid points = %d, smallest spacing in current grid = %1.5e, points in such equispaced grid = %d\n', N+1, deltax_min, equi);

    % ---------------------------------------------------------------------------------------
    % discretize BVP w/ finite differences and use Newton's Method to get a converged w
    % At the end of each Newton iteration, print l+1 and check

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Newton's Method for each new grid
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    % iterations with a new grid size
    Np1 = N+1; 
    % initiate iteration number 
    iter = 0;
    
    % Print the title and the column headings for the Newton results table.
    fprintf(' NEWTON RESULTS FOR GRID #%d', G+1);
    fprintf('\n    l+1     check\n');
    fprintf(OutputFile, ' NEWTON RESULTS FOR GRID #%d', G+1);
    fprintf(OutputFile, '\n    l+1     check\n');

    % Print a horizontal line below the column headings.
    fprintf('%s\n','---------------------------------------------------');
    fprintf(OutputFile, '%s\n','---------------------------------------------------');

    % reset check criteria for new round of Newton iterations
    check = 10.0*epsilon;

    % while loop for Newton's Method iterations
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

            % computing Jacobian Matrix (based on given BVP ODE)
            % using equations from HO 24 (m = dx(i) and p = dx(ip1))
            m = dx(i);
            p = dx(ip1);
            
            subdiag(ip1) = 2/(m*(m+p)) - (20*p*w(ip1))/(m*(m+p));
            maindiag(ip1) = -2/(m*p) + ...
                (20/(m*p*(m+p)))*(m^2*w(ip1+1) + (p^2 - m^2)*w(ip1) - p^2*w(ip1-1)) + ...
                (20*w(ip1)*(p-m)/(m*p));
            superdiag(ip1) = 2/(p*(m+p)) + (20*m*w(ip1))/(p*(m+p));

            % computing F (multiplying by -1), based on the given BVP ODE
            % Stores RHS now and eventually delta_w.
            delta_w(ip1) = -1*((m*w(ip1+1)-(m+p)*w(ip1)+p*w(ip1-1))/(.5*m*p*(m+p)) ... 
                + ((20*w(ip1))/(m*p*(m+p)))*(m^2*w(ip1+1) + (p^2-m^2)*w(ip1) - p^2*w(ip1-1)));
        end

        % set the bottom row of the linear system
        subdiag(Np1) = 0;
        maindiag(Np1) = 1;
        delta_w(Np1) = -1*(w(Np1) - beta);  % Stores RHS now and eventually w.

        % Perform an LU Decomposition on the coefficient matrix.
        [subdiag, maindiag, superdiag] = LUdecomp(Np1, subdiag, maindiag, superdiag);

        % Perform a Forward Solve and a Back Solve.
        [delta_w] = FsolveBsolve(Np1, subdiag, maindiag, superdiag, delta_w);
    
        % denominator for check criteria
        denom = norm(w,Np1);

        % calculate new w vector
        for i = 1:N
            w(i) = w(i) + delta_w(i);
        end 

        % calculate check criteria for old w vector 
        numerator = norm(delta_w, Np1);
        check = numerator/denom;

        % Print one row of the Newton results table.
        fprintf(' %5d   %1.7e\n', iter+1, check);
        fprintf(OutputFile, ' %5d   %1.7e\n', iter+1, check);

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
    fprintf(' Newton''s Method has converged after %d iterations',iter);
    fprintf(OutputFile, ' Newton''s Method has converged after %d iterations',iter);

    % ---------------------------------------------------------------------------------------
    % calculating max error for the grid
    error = 0.0;
    maxabsError = 0.0;
    xmaxabsError = a;

    % Loop to find max error and location
    for i = 0:N-1
        ip1 = i+1;

        % Calculate the analytical soln at x.
        yactual = y(x(ip1));

        % Accumulate |error|_max and the x value at which it occurs.
        error = yactual - w(ip1);
        if abs(error) > maxabsError
            maxabsError = abs(error);
            xmaxabsError = x(ip1);
        end
    end

    % Print a conclusion statement containing |e|max and the x location at which it occurred
    fprintf(' \n|error|max = %1.4e at x = %4.4f', maxabsError, xmaxabsError);
    fprintf(OutputFile, ' \n|error|max = %1.4e at x = %4.4f', maxabsError, xmaxabsError);

    %---------------------------------------------------------------------------------------
    % Print final BVP Integration results for specific grid
    % Print the title and the column headings for the results table
    % for the final integration of the BVP with this specific grid.
    fprintf(' \n\n              FINAL BVP INTEGRATION RESULTS FOR GRID #%d', G+1);
    fprintf('\n     i            x                    dx                    w\n');
    fprintf(OutputFile, ' \n\n              FINAL BVP INTEGRATION RESULTS FOR GRID #%d', G+1);
    fprintf(OutputFile, '\n     i            x                    dx                    w\n');

    % Print another horizontal line.
    fprintf('%s\n','--------------------------------------------------------------------------');
    fprintf(OutputFile, '%s\n','--------------------------------------------------------------------------');

    % variable for i=0
    i = 0;

    % Print the information for i=0.
    fprintf(' %5d       %1.7e       %1.7e       %1.7e\n', i, x(1), dx(1), w(1));
    fprintf(OutputFile, ' %5d       %1.7e       %1.7e       %1.7e\n', i, x(1), dx(1), w(1));

    for i = 1:N
        ip1 = i + 1;

        % Print table values for each i
        fprintf(' %5d       %1.7e       %1.7e       %+1.7e\n', i, x(ip1), dx(ip1), w(ip1));
        fprintf(OutputFile, ' %5d       %1.7e       %1.7e       %+1.7e\n', i, x(ip1), dx(ip1), w(ip1));
    end

    % Print another horizontal line.
    fprintf('%s\n','--------------------------------------------------------------------------');
    fprintf(OutputFile, '%s\n','--------------------------------------------------------------------------');

    %---------------------------------------------------------------------------------------
    % Setting up the new grid for the next time through the loop
    % computing each Ci,i+1 and Cequi (also computing the max Ci,i+1, which
    % will be used to determine if we need to create another grid)
    Ci_max = 0.0;
    sum = 0.0;
    for i = 0:N-1
        ip1 = i+1;

        % computing Ci,i+1 based on the Pythag. Theorem formula from class
        % rewriting vector as a vector of all Ci,i+1 values
        delta_w(ip1) = ((dx(ip1))^2 + (w(ip1+1)-w(ip1))^2)^.5;

        % finding max value of Ci,i+1 to determine if we need a new grid
        if delta_w(ip1) > Ci_max
            Ci_max = delta_w(ip1);
        end 

        % finding sum of all Ci,i+1 to calculate Cequi
        sum = sum + delta_w(ip1);
    end
    Cequi = sum/N;

    % Update
    for i = 1:N
        NeedNewPt(i) = 0;
    end 

    % Increment G by one 
    G = G + 1;

end 

% Print the title and the column headings for the final results table
%for the final integration of the BVP.
fprintf('\n\n%42s\n\n%6s%14s%22s\n', ' RESULTS FOR FINAL BVP INTEGRATION GRID', 'i', 'x', 'w');
fprintf(OutputFile, '\n\n%42s\n\n%6s%14s%22s\n', ' RESULTS FOR FINAL BVP INTEGRATION GRID', 'i', 'x', 'w');

% Print another horizontal line.
fprintf('%s\n','---------------------------------------------------');
fprintf(OutputFile, '%s\n','---------------------------------------------------');

% variable for i=0
i = 0.0;

% Print the information for i=0.
fprintf(' %5d       %1.7e        %+1.7e\n', i, x(1), w(1));
fprintf(OutputFile, ' %5d       %1.7e        %+1.7e\n', i, x(1), w(1));

for i = 1:N
    ip1 = i + 1;

    % Print table values for each i
    fprintf(' %5d       %1.7e        %+1.7e\n', i, x(ip1), w(ip1));
    fprintf(OutputFile, ' %5d       %1.7e        %+1.7e\n', i, x(ip1), w(ip1));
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

% user-defined function for the Euclidean Norm
function answer = norm(v, Nplus1)

sum = 0;
for i = 1:Nplus1
    sum = sum + (v(i))^2;
end
answer = (sum)^.5;

return
end

% function for the analytical soln. 
function answer = y(x)

answer = tanh(10*x-5);

return
end
