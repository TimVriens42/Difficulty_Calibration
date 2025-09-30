function [p_value, t_stat] = pitman_morgan_test(X, Y)
    % Calculates the t and p-value for the correlation based on Morgan 1939

    n = length(X);

    % Compute the difference and sum
    D = Y - X;
    S = (X + Y);

    % Compute Pearson correlation
    r = corr(D, S);

    % Compute t-statistic
    t_stat = r * sqrt((n - 2) / (1 - r^2));

    % Two-tailed p-value
    p_value = 2 * (1 - tcdf(abs(t_stat), n - 2));

end