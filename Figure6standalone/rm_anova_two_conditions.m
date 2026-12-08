function [p_condition, p_bonf] = rm_anova_two_conditions(A, B)
% A and B are N × T matrices (N subjects, T time points)

    [N1, T] = size(A);
    [N2, ~] = size(B);
    
    % --- Build long-format table ---
    Y = [A(:); B(:)];
    
    Condition = [ ...
        repmat("A", N1*T, 1); ...
        repmat("B", N2*T, 1)];
    
    Time = repmat((1:T)', N1+N2, 1);
    
    Subject = [ ...
        repelem((1:N1)', T); ...
        repelem((N1+1:N1+N2)', T)];
    
    tbl = table(Y, categorical(Condition), Time, categorical(Subject), ...
        'VariableNames', {'Response','Condition','Time','Subject'});
    
    % --- Fit linear mixed-effects model ---
    lme = fitlme(tbl, ...
        'Response ~ Condition * Time + (1|Subject)');
    
    anovaTbl = anova(lme);
    
    % --- Extract Condition main effect ---
    rowIdx = strcmp(anovaTbl.Term, 'Condition');
    p_condition = anovaTbl.pValue(rowIdx);
    
    % --- Bonferroni correction across time points ---
    p_bonf = min(p_condition * T, 1);

end
