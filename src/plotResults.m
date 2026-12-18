% ----------------------------------------------------------------------
% Plot the residual histories and the spectrum of the iteration operator.
% ----------------------------------------------------------------------
function plotResults( par, gr, op, ev, results, rates )

  colours = lines(length(results));
  markers = {'o','s','^','v','d','x','+','*','p','h'};

  % --- residual histories ---
  figure(1); clf;
  for i=1:length(results)
    r = results{i};
    semilogy( 0:length(r.res)-1, r.res, '-', 'Color',colours(i,:), 'Marker',markers{mod(i-1,10)+1}, ...
              'MarkerIndices',1:max(1,floor(length(r.res)/12)):length(r.res), 'DisplayName',r.method ); hold on;
  end
  if( strcmp(par.solver,'jacobi') )
    kMax = max(cellfun(@(r) length(r.res),results));
    k = 0:kMax;
    semilogy( k, rates.rhoNone.^k, 'k--', 'LineWidth',1, 'DisplayName',sprintf('\\rho=%.4f (none)',rates.rhoNone) );
    semilogy( k, rates.rhoDefl.^k, 'k:',  'LineWidth',1.5, 'DisplayName',sprintf('\\rho=%.4f (deflated)',rates.rhoDefl) );
  end
  hold off; grid on;
  ylim([max(1e-14,par.tol/100), 10]);
  xlabel('iteration (matrix-vector products)'); ylabel('relative residual');
  if( par.order==4 ) bcStr=sprintf(' (%s)',par.bcApproach); else bcStr=''; end
  if( par.nd==2 ) ndStr='2D '; else ndStr=''; end
  title({sprintf('%s%s: problem=%s, N=%d, order=%d%s',ndStr,par.solver,par.problem,par.N,par.order,bcStr), ...
         sprintf('N_D=%d, eigType=%s, lift=%s',ev.ND,par.eigType,par.lift)});
  if( par.xMax>0 ) xlim([0,par.xMax]); end
  legend('Location','eastoutside');

  if( par.savePlots )
    name = sprintf('%s/%s%sN%dND%d%sResiduals.pdf', par.figDir, par.problem, par.solver, par.N, ev.ND, par.plotSuffix);
    exportgraphics(gcf, name); fprintf('Saved %s\n',name);
  end

  % --- spectrum of the (reduced) Jacobi iteration operator ---
  figure(2); clf;
  lam = sqrt(ev.lam2All);
  mu  = rates.muAll;
  plot( lam, mu, 'b.-', 'DisplayName','\mu(\lambda_m)' ); hold on;
  plot( lam(1:ev.ND), mu(1:ev.ND), 'ro', 'MarkerSize',10, 'DisplayName','deflated' );
  plot( [lam(1),lam(end)], [rates.rhoDefl,rates.rhoDefl], 'k:', 'DisplayName','rate after deflation' );
  hold off; grid on;
  xlabel('\lambda'); ylabel('\mu = eigenvalue of S');
  title(sprintf('Damped Jacobi \\omega_J=%.3g, N=%d, N_D=%d',par.omegaJ,par.N,ev.ND));
  legend('Location','southwest');

  if( par.savePlots )
    name = sprintf('%s/%sN%dND%d%sSpectrum.pdf', par.figDir, par.problem, par.N, ev.ND, par.plotSuffix);
    exportgraphics(gcf, name); fprintf('Saved %s\n',name);
  end

end
