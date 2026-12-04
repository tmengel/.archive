void corr(){ TFile fn("noise.root"); auto*s=(TH2D*)fn.Get("sig"); TH2D*hl=0;
  for(int c=0;c<6;c++){TFile f(Form("lead_%d.root",c)); auto*q=(TH2D*)f.Get("hlead"); if(!hl){hl=(TH2D*)q->Clone("hl");hl->SetDirectory(0);} else hl->Add(q);}
  double ms=0,ml=0; int n=0; for(int a=5;a<=20;a++) for(int b=1;b<=64;b++){ms+=s->GetBinContent(a,b); ml+=hl->GetBinContent(a,b); n++;} ms/=n; ml/=n;
  TProfile p("p","",8,0.6,2.2); std::vector<double> x,y;
  for(int a=5;a<=20;a++) for(int b=1;b<=64;b++){ double r=s->GetBinContent(a,b)/ms, l=hl->GetBinContent(a,b)/ml; p.Fill(r,l); x.push_back(r); y.push_back(l);}
  printf("towers %d, Pearson r(noise sigma, lead rate) = %.2f\n",n,TGraph(n,x.data(),y.data()).GetCorrelationFactor());
  for(int b=1;b<=8;b++) if(p.GetBinEntries(b)>0) printf("  sigma/<sigma> %.1f-%.1f: %4.0f towers, lead rate %.2fx\n",p.GetXaxis()->GetBinLowEdge(b),p.GetXaxis()->GetBinUpEdge(b),p.GetBinEntries(b),p.GetBinContent(b)); }
