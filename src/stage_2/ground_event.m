function [value, isterminal, direction] = ground_event(~, z)

value = z(2);      % Ground is y = 0

isterminal = 1;    % Stop integration at ground impact

direction = -1;    % Only detect downward crossings

end