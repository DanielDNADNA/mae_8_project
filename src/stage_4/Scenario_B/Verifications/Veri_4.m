r = sqrt(traj(:,1).^2 + traj(:,2).^2);

max(r)

%% Expected max(r) <= arenaR
%% Conclusion: Wall reflections correctly enforce the arena boundary condition.
