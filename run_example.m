% Guided resonance of a silicon pillar array in oxide: single layer and bilayer.
clear; close all; s = struct('a',1,'M',3,'eps1',1.45^2,'eps2',1.45^2); pc = struct('d',0.4,'eps',1.45^2,'rods',[0 0 0.12 3.45^2]);
f = linspace(0.62,0.685,66); s.layers = {pc}; o = rcwa(s,1./f); [~,i] = min(o.T);
g = struct('d',2.6,'eps',1.45^2); s.layers = {pc,g,pc}; b = rcwa(s,1./f);
figure('Color','w'); plot(f,o.T,f,b.T,'LineWidth',1.4); grid on; xlabel('a / \lambda'); ylabel('transmission'); legend('single layer','two layers, gap 2.6a','Location','best'); saveas(gcf,'example.png');
fprintf('transmission minimum %.4f at a/lambda = %.4f, max |R+T-1| = %.1e\n',o.T(i),f(i),max(abs([o.R+o.T b.R+b.T]-1)));
