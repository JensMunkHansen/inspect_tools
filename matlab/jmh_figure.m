% $Id: jmh_figure.m,v 1.9 2012/03/22 13:16:48 jmh Exp $
function fh = jmh_figure(varargin)
  if (nargin == 1 && strcmp(filename, 'test'))
    fh = jmh_figure_test;
    clear
    return
  end

  % Defaults
  st.units         = 'cm';
  st.width         = 17.1;
  st.height        = 17.1;
  st.Visible       = 'off';
  st.Color         = 'none';%[0.8 0.8 0.8];
  st.InvertHardcopy = 'off';
  st.DefaultTextInterpreter = 'tex';
  st.DefaultLineLineWidth = 1.0;
  st.FontSize      = 10;
  st.DataAspectRatio = 'default';
  store = st;

  st = va_arg(st,varargin);

  if (store.width ~= st.width)
    % TODO: Support more units
    if (strcmp(st.units,'inches') || strcmp(st.units,'cm'))
      if (strcmp(st.units,'inches'))
        st.width = st.width * 2.54;
        st.units = 'cm';
      end
    else
      help(mfilename), error(mfilename);
    end
  end

  fh = figure('Visible',st.Visible);
  set(gca,'FontSize',st.FontSize);
  if ~strcmp(st.DataAspectRatio,'none')
    set(gca,'DataAspectRatio',[1 1 1]);
  end
  set(fh,'DefaultTextFontSize',st.FontSize);
  set(fh,'DefaultAxesFontSize',st.FontSize);
  set(fh,'DefaultTextInterpreter',st.DefaultTextInterpreter);
  set(fh,'DefaultLineLineWidth',st.DefaultLineLineWidth);

  set(fh, 'Color', st.Color)
  set(fh,'InvertHardcopy',st.InvertHardcopy);
  set(fh, 'PaperPositionMode', 'manual');
  set(fh, 'PaperUnits', 'centimeters');
  set(fh, 'PaperPosition', [0 0 st.width st.height]);

  % TODO: Fix it
  %  set(fh, 'Units', 'centimeters');
  %  pos = get(fh, 'Position');
  %  set(fh, 'Position', [pos(1) pos(2) st.width st.height]);

  lort = 'Courier';
  lort = 'FixedWidth';
  lort = 'Helvetica'; % Default
  set(fh,'DefaultTextFontName',lort);
  set(fh,'DefaultAxesFontName',lort);
  set(fh,'DefaultUicontrolFontName',lort);

  drawnow;
  robot = java.awt.Robot;
  robot.keyPress(18);
  robot.keyPress(9);
  robot.keyRelease(9);
  robot.keyRelease(18);
  robot.setAutoDelay(2000);

end

function fh = jmh_figure_test()
  fh = 0;
end
