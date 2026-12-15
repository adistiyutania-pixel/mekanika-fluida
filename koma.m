function s = koma(x)
  s = strrep(sprintf('%.5f', x), '.', '{,}');
end
