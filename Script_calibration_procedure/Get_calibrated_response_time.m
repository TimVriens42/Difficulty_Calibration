
function Response_time = Get_calibrated_response_time(target_accuracy,p_correct,RT_VE,RT_E,RT_H,RT_VH,Initial_RT,RT_prior,calibration_precision)
% Get_calibrated_response_time function for performing the tuning step of
% the calibration of the response time. Generates the reaction time limit
% that ensures the participant is most likely to, on average, perform
% around the target accuracy variable value.
%   Input: 
%       target_accuracy: a scalar, with value between 0 and 1, representing
%           the accuracy that the calibration procedure aims to approximate
%       p_correct: a scalar, with value between 0 and 1, that should be
%           calculated as the probability that the participant was
%           correct. This should be equal to the number of trials that the
%           participant responded to in a correct manner over the total of
%           trials performed. This value should be equal to (p(r=c) in
%           Equation 2) 
%       RT_VE: an array, containing the response times (in ms) for each 
%           correctly performed task of the very easy difficulty level
%       RT_E: an array, containing the response times (in ms) for each 
%           correctly performed task of the easy difficulty level
%       RT_H: an array, containing the response times (in ms) for each 
%           correctly performed task of the hard difficulty level
%       RT_VH: an array, containing the response times (in ms) for each 
%           correctly performed task of the very hard difficulty level
%       Initial_RT: a scalar, indicating the maximum time (in ms) that a
%           participant can recieve for the task.
%       RT_prior: a scalar, indicating the prior value for any difficulty
%           level, used when no correct observations for that difficulty
%           level are present.
%       calibration_precision: a scalar, indicating the precision (in ms)
%           of the calibration procedure.
%   Output:
%       Response_time: a scalar value equal to the optimal response time
%           (in ms), ensuring that the accuracy of the participant is (on
%           average) as close as possible to the target accuracy value.
%
%
% 


    % Calculate the value of p(RT<RT_c|r=c) (see Equation 8)
    if p_correct == 0
        p_correct = 0.001; % Prevent dividing by zero
    end
    calibration_probability = target_accuracy/(p_correct);
    
    % Initialize a variable tracking the found standard deviations (see
    % Equation 7)
    total_sd = [];
    
    % For each difficulty level, calculate the mean and variance, for use
    % in Equations 6 and 7.
    
    if ~isempty(RT_VE)
        log_RT_VE = log(RT_VE); % Perform log transformation
        mu_VE = mean(log_RT_VE); % Mean of the log reaction time
        for i = 1:length(RT_VE)
            total_sd = [total_sd (log_RT_VE(i)-mu_VE)^2]; % Keep track of the variance of the log reaction time
        end
    else
        mu_VE = 0;
    end
    if ~isempty(RT_E)
        log_RT_E = log(RT_E); % Perform log transformation
        mu_E = mean(log_RT_E); % Mean of the log reaction time
        for i = 1:length(RT_E)
            total_sd = [total_sd (log_RT_E(i)-mu_E)^2]; % Keep track of the variance of the log reaction time
        end
    else
        mu_E = 0;
    end
    if ~isempty(RT_H)
        log_RT_H = log(1./RT_H); % Perform log transformation
        mu_H = mean(log_RT_H); % Mean of the log reaction time
        for i = 1:length(RT_H)
            total_sd = [total_sd (log_RT_H(i)-mu_H)^2]; % Keep track of the variance of the log reaction time
        end
    else
        mu_H = 0;
    end
    if ~isempty(RT_VH)
        log_RT_VH = log(1./RT_VH); % Perform log transformation
        mu_VH = mean(log_RT_VH); % Mean of the log reaction time
        for i = 1:length(RT_VH)
            total_sd = [total_sd (log_RT_VH(i)-mu_VH)^2]; % Keep track of the variance of the log reaction time
        end
    else
        mu_VH = 0;
    end
    sigma_mean = sqrt(mean(total_sd)); % Calculate sigma according to Equation 7
    if sigma_mean == 0 
        % If sigma is zero, set it to a low value to prevent estimating
        % from normal distributions with a standard deviation of 0
        sigma_mean = 0.01; 
    end
    
    total_trials = length(RT_VE)+length(RT_E)+length(RT_H)+length(RT_VH);
    if total_trials > 0
        RT_list = (1:floor(Initial_RT/calibration_precision))*calibration_precision;
        log_RT_list = log(RT_list); % Perform log transformation
        log_prior_RT = log(RT_prior); % Log-transform the prior
        acc_values = []; % For tracking the output
        for counter = 1:length(log_RT_list)
            % For each RT to test, estimate the accuracy if that RT value
            % were the cutoff RT
            x = log_RT_list(counter);
            accuracy = Get_accuracy(log_prior_RT,mu_VE,length(RT_VE),mu_E,length(RT_E),mu_H,length(RT_H),mu_VH,length(RT_VH),sigma_mean,x);
            acc_values = [acc_values accuracy];
        end
        % Calculate optimal response time
        min_arg = max(find(abs(acc_values-calibration_probability)==min(abs(acc_values-calibration_probability)))); % If multiple values are optimal, take the final value
        Response_time = calibration_precision*min_arg;
    else
        Response_time = Initial_RT;
    end
end

function [prob] = Get_accuracy(log_initial_RT,mu_VE,len_VE,mu_E,len_E,mu_H,len_H,mu_VH,len_VH,sigma_mean,x)
    % Function for use with the Calibration function. Performs the
    % assessment of a single set of reaction times, estimating the accuracy
    % if the value x was the cutoff RT, by performs the calculation of
    % p(log(RT)<log(x)|r=c) as detailed in Equation 9

    if len_VE == 0
        len_VE = 1;
        mu_VE = RT_prior;
    end
    if len_E == 0
        len_E = 1;
        mu_E = RT_prior;
    end
    if len_H == 0
        len_H = 1;
        mu_H = RT_prior;
    end
    if len_VH == 0
        len_VH = 1;
        mu_VH = RT_prior;
    end
    total_trials = len_VE+len_E+len_H+len_VH;
    if ~(total_trials == 0)
        if len_VE>0
            p_VE_correct = len_VE/total_trials*normcdf(x,mu_VE,sigma_mean);            
        else
            p_VE_correct = 0;
        end
        if len_E>0
            p_E_correct = len_E/total_trials*normcdf(x,mu_E,sigma_mean);            
        else
            p_E_correct = 0;
        end
        if len_H>0
            p_H_correct = len_H/total_trials*normcdf(x,mu_H,sigma_mean);            
        else
            p_H_correct = 0;
        end
        if len_VH>0
            p_VH_correct = len_VH/total_trials*normcdf(x,mu_VH,sigma_mean);            
        else
            p_VH_correct = 0;
        end
    end
    prob = p_VE_correct+p_E_correct+p_H_correct+p_VH_correct;
end