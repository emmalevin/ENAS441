% This code implements the explicit multistep
% method with k=3 and r=3 to integrate an IVP. 

function main

% Clear previous work.
clc;        % Clear the command window.
clear;      % Clear the workspace (i.e., clear all variables from memory).
close all;  % Close all previously opened figures or images.

% Open an output file.
OutputFile = fopen('ENAS441_pset03_Explicit.txt','w');

% Print title to the screen and to the output file.
fprintf('\n OUTPUT FROM ENAS441_Pset3_Explicit.m \n\n');
fprintf(OutputFile, '\n OUTPUT FROM ENAS441_Pset3_Explicit.m \n\n');

% Initialize some variables.
t0 = 0.0;             % t value at which ODE integration will begin
y0 = 1.0;             % y value at which ODE integration will begin

prompt = 'Please input the value of tf.\n';
tfinal = input(prompt);    % t value at which ODE integration will end    

% Initialize step size and number of steps.
% in this case, h is fixed (.1)
h = .1;    %  desired step size
N = floor ((tfinal-t0)/h + 0.1);  % Total number of steps to be taken
h = (tfinal-t0)/N;    % Actual step size so that integration ends at tfinal

% characteristics of the Explicit multistep method
k_method = 3.0;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% ------------------------ RK4 + Explicit Method --------------------------
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% initial variables (t0, y0, tfinal, h, and N remain the same

% Print information about the method and the problem to the screen and to the output file.
fprintf(' \n We use the RK4 Method with h = %3.3f to begin integrating a first-order ODE IVP.\n', h);
fprintf(' We then use Milne''s Method to integrate the remainder of the first order ODE IVP.\n');
fprintf(' Our total integration interval is from t = %4.3f to t = %4.3f with initial y value = %4.3f\n\n', t0, tfinal, y0);

fprintf(OutputFile, ' \n We use the RK4 Method with h = %3.3f to begin integrating a first-order ODE IVP.\n', h);
fprintf(OutputFile, ' We then use Milne''s Method to integrate the remainder of the first order ODE IVP.\n');
fprintf(OutputFile, ' Our total integration interval is from t = %4.3f to t = %4.3f with initial y value = %4.3f\n\n', t0, tfinal, y0);

% Print the column headings for the results table.
fprintf('%6s%20s%22s%26s%29s\n', 'i', 't', 'w', 'y', 'GTE');
fprintf(OutputFile, '%6s%20s%22s%26s%29s\n', 'i', 't', 'w', 'y', 'GTE');

% Print a horizontal line below the column headings.
fprintf('%s\n','------------------------------------------------------------------------------------------------------------------------');
fprintf(OutputFile, '%s\n','------------------------------------------------------------------------------------------------------------------------');

% Prepare for the main loop. Reinitialize our variables 
i = 0;
told = t0;
wold = y0;
fold = f(told,wold);

% initializing previous w values to begin our explicit multistep method
w_i_minus_3 = y0;
w_i_minus_2 = y0;
w_i_minus_1 = y0;
w_i = y0;

% initializing previous f values to begin our explicit multistep method
f_i_minus_2 = y0;
f_i_minus_1 = y0;
f_i = y0;

% initializing information important for the GTE
yactual = y0;
GTE = 0;
maxabsGTE = 0.d0;
tmaxabsGTE = told;

% Print the information for i=0.
fprintf(' %5d             %10.6f          %+1.10e          %+1.10e          %+1.10e\n', i, told, wold, yactual, GTE);
fprintf(OutputFile, ' %5d             %10.6f          %+1.10e          %+1.10e          %+1.10e\n', i, told, wold, yactual, GTE);

% ----------------- Main loop for RK4 initialization phase ----------------
for i = 0:k_method-1
    
    tnew = told + h;                         % update t by adding h
                       
    k1 = fold;                               % step 1 (k1)
    f1 = f(told + h/2.0, wold + (h/2.0)*k1); % step 2 (evaluate f with k1 
    k2 = f1;                                 % to find k2)
    f2 = f(told + h/2.0, wold + (h/2.0)*k2); % step 3 (evaluate f with k2
    k3 = f2;                                 % to find k3);
    f3 = f(told + h, wold + h*k3);           % step 4 (evaluate f with k3
    k4 = f3;                                 % to find k4)

    % step 5 (compute wnew with the given k values)
    wnew = wold + (h/6.0)*(k1 + 2.0*k2 + 2.0*k3 + k4);

    % new f values
    fnew = f(tnew,wnew);  

    % assigning previous w values to prepare for Milne's Method
    w_i_minus_3 = w_i_minus_2;
    w_i_minus_2 = w_i_minus_1;
    w_i_minus_1 = wold;
    w_i = wnew;

    % assigning previous f values to prepare for Milne's Method
    f_i_minus_2 = f_i_minus_1;
    f_i_minus_1 = fold;
    f_i = fnew;

    % Calculate the analytical soln at tnew.
    yactual = y(tnew);

    % Calculate GTE and Accumulate |GTE|_max and the t value at which it occurs.
    GTE = yactual - wnew;
    if abs(GTE) > maxabsGTE
        maxabsGTE = abs(GTE);
        tmaxabsGTE = tnew;
    end

    % Print one row of the results table 
    fprintf(' %5d             %10.6f          %+1.10e          %+1.10e          %+1.10e\n', i+1, tnew, wnew, yactual, GTE);
    fprintf(OutputFile, ' %5d             %10.6f          %+1.10e          %+1.10e          %+1.10e\n', i+1, tnew, wnew, yactual, GTE);

    % Prepare for the next time through the loop.
    told = tnew;  
    wold = wnew;
    fold = fnew;
end

% --------------- Main loop for Milne's Method Implementation -------------
for i = k_method:N-1
    
    tnew = told + h;                         % update t by adding h

    % Milne's Method eqn (Handout 10 page 4)
    wnew = w_i_minus_3 + (4/3)*h*(2*f_i - f_i_minus_1 + 2*f_i_minus_2);               

    % new f values (single function eval for each method implementation)
    fnew = f(tnew,wnew);  

    % Calculate the analytical soln at tnew.
    yactual = y(tnew);

    % Calculate GTE and Accumulate |GTE|_max and the t value at which it occurs.
    GTE = yactual - wnew;
    if abs(GTE) > maxabsGTE
        maxabsGTE = abs(GTE);
        tmaxabsGTE = tnew;
    end

    % Print one row of the results table 
    fprintf(' %5d             %10.6f          %+1.10e          %+1.10e          %+1.10e\n', i+1, tnew, wnew, yactual, GTE);
    fprintf(OutputFile, ' %5d             %10.6f          %+1.10e          %+1.10e          %+1.10e\n', i+1, tnew, wnew, yactual, GTE);

    % assign previous w values to prepare for next round of Milne's method
    w_i_minus_3 = w_i_minus_2;
    w_i_minus_2 = w_i_minus_1;
    w_i_minus_1 = w_i;
    w_i = wnew;

    % assign previous f values to prepare for next round of Milne's method
    f_i_minus_2 = f_i_minus_1;
    f_i_minus_1 = f_i;
    f_i = fnew;

    % prepare for the next time through the loop.
    told = tnew;  

end

% Print another horizontal line.
fprintf('%s\n','------------------------------------------------------------------------------------------------------------------------');
fprintf(OutputFile, '%s\n','------------------------------------------------------------------------------------------------------------------------');

% Print a conclusion statement.
fprintf(' End of integration interval reached after %5d steps.\n |GTE|max = %1.4e at t = %4.4f\n\n',N, maxabsGTE, tmaxabsGTE);
fprintf(OutputFile, ' End of integration interval reached after %5d steps.\n |GTE|max = %1.4e at t = %4.4f\n\n',N, maxabsGTE, tmaxabsGTE);

% Close the output file.
fclose(OutputFile);

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% -------------------------- Other functions -----------------------------
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% function for the RHS of the ODE.   
function answer = f(t, y)

answer = -y + t + 1;

return
end

% function for the analytical soln.  
function answer = y(t)

answer = t + exp(-t);

return
end