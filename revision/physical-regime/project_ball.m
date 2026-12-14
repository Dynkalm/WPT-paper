function x=project_ball(x)
% Euclidean projection onto the nonnegative unit ball.
x = max(x,0); x = x/max(norm(x),1);
end
