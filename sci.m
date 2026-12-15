function s = sci(x)
  e = floor(log10(abs(x)));  m = x / 10^e;
  s = strrep(sprintf('%.2f\\times10^{%d}', m, e), '.', '{,}');
end
