void Macro_Proj()
{
    double start = 492.0;
    double end = 503.0;
    double mass_K = 497.611;
    double Mean_life = 0.8954*1e-10;

    TFile *fi = new TFile("V0_data.root");
    TTree *tr = (TTree*)fi->Get("Ks2pipi_dd/DecayTree");

    Double_t h1_PZ, h1_PX, h1_PY, h1_M;
    tr->SetBranchAddress("h1_PZ",&h1_PZ);
    tr->SetBranchAddress("h1_PX",&h1_PX);
    tr->SetBranchAddress("h1_PY",&h1_PY);
    tr->SetBranchAddress("h1_M",&h1_M);

    Double_t h2_PZ, h2_PX, h2_PY, h2_M;
    tr->SetBranchAddress("h2_PZ",&h2_PZ);
    tr->SetBranchAddress("h2_PX",&h2_PX);
    tr->SetBranchAddress("h2_PY",&h2_PY);
    tr->SetBranchAddress("h2_M",&h2_M);

    Double_t KS0_OWNPV_X, KS0_OWNPV_Y, KS0_OWNPV_Z, KS0_ENDVERTEX_X, KS0_ENDVERTEX_Y, KS0_ENDVERTEX_Z;
    tr->SetBranchAddress("KS0_OWNPV_X",&KS0_OWNPV_X);
    tr->SetBranchAddress("KS0_OWNPV_Y",&KS0_OWNPV_Y);
    tr->SetBranchAddress("KS0_OWNPV_Z",&KS0_OWNPV_Z);
    tr->SetBranchAddress("KS0_ENDVERTEX_X",&KS0_ENDVERTEX_X);
    tr->SetBranchAddress("KS0_ENDVERTEX_Y",&KS0_ENDVERTEX_Y);
    tr->SetBranchAddress("KS0_ENDVERTEX_Z",&KS0_ENDVERTEX_Z);
    
    int nev_s = tr->GetEntries();
    
    TH1F *hsum = new TH1F("#sqrt{s}", " #sqrt{s}_{#pi^{-}#pi^{+}}", 100, 445.0, 550.0);
    TH1F *hexp = new TH1F("K^{0}_{S} #tau ", "K^{0}_{S} Life time #tau", 150, 0.0, 8e-10);

    hsum->GetXaxis()->SetTitle("m_{#pi^{-}#pi^{+}} [Mev]");
    hsum->GetYaxis()->SetTitle("Events / bin");
    hsum->SetMarkerColor(9);
    hsum->SetMarkerSize(1.1);
    hsum->SetMarkerStyle(20);

    hexp->GetXaxis()->SetTitle("Time [s]");
    hexp->GetYaxis()->SetTitle("Events / bin");
    hexp->SetMarkerColor(9);
    hexp->SetMarkerSize(1.1);
    hexp->SetMarkerStyle(20);

    for(int i=0;i<nev_s;i++){
        tr->GetEntry(i);
        
        TLorentzVector vh1;
        TLorentzVector vh2;
        vh1.SetPxPyPzE(h1_PX, h1_PY, h1_PZ, pow( pow(h1_PX,2) + pow(h1_PY,2) + pow(h1_PZ,2) + pow(h1_M,2), 0.5));
        vh2.SetPxPyPzE(h2_PX, h2_PY, h2_PZ, pow( pow(h2_PX,2) + pow(h2_PY,2) + pow(h2_PZ,2) + pow(h2_M,2), 0.5));
        TLorentzVector vh_sum = vh1 + vh2;
        hsum->Fill(vh_sum.M());

        if (vh_sum.M() > start && vh_sum.M() < end){
        double L = pow( pow(KS0_ENDVERTEX_X*1e-2 - KS0_OWNPV_X*1e-3,2) + pow(KS0_ENDVERTEX_Y*1e-2 - KS0_OWNPV_Y*1e-3,2) + pow(KS0_ENDVERTEX_Z*1e-2 - KS0_OWNPV_Z*1e-3,2), 0.5);
        double t = L * vh_sum.M() / vh_sum.P() / 299792458;
        hexp->Fill(t);}
    }

    hsum->Sumw2();
    hexp->Sumw2();

    TCanvas *c1 = new TCanvas("c1","",100,10,640,480);
    c1->SetLeftMargin(0.13);

    TF1* gausspol = new TF1("gausspol", "gaus(0) + pol2(3)", 448.0, 546.0);

    //wizualizacja zakresu do liczenia S i B oraz czasu życia
    //TF1* gausspol = new TF1("gausspol", "gaus(0) + pol2(3)", start, end);

    //parametry na oko odczytane z wykresu i tabelki
    gausspol->SetParameter(1, 498);
    gausspol->SetParameter(2, 22.5);
    hsum->Fit(gausspol, "RQ");
    
    gPad->Update();
    TPaveStats *st = (TPaveStats*)hsum->FindObject("stats");
    st->SetX1NDC(0.7);
    st->SetX2NDC(0.9);
    st->SetY1NDC(0.72);
    st->SetY2NDC(0.9);
    TLegend *leg1 = new TLegend(0.7,0.58,0.9,0.7);
    leg1->AddEntry(hsum, "Data", "ep");
    leg1->AddEntry(gausspol, "Fit gauss", "l");
    leg1->SetBorderSize(0);
    leg1->Draw();

    double M = gausspol->GetParameter(1);
    double M_err = gausspol->GetParError(1);
    double uM = M_err/M;

    cout << endl << endl << "Mass:      " << M << "         Unc:    " << M_err << "          Rel unc:    " << uM << endl;
    cout << "Mass_{obs} - Mass_{exp}:   " << M - mass_K << endl;
    cout << "(Mass_{obs} - Mass_{exp}) / Mass_{obs}:    " << (M - mass_K)/M << endl << endl << endl;

    TF1* gauss2 = new TF1("gauss2", "gaus", 448.0, 546.0);
    TF1* back = new TF1("back", "pol2", 448.0, 546.0);

    gauss2->FixParameter(0, gausspol->GetParameter(0));
    gauss2->FixParameter(1, gausspol->GetParameter(1));
    gauss2->FixParameter(2, gausspol->GetParameter(2));
    back->FixParameter(0, gausspol->GetParameter(3));
    back->FixParameter(1, gausspol->GetParameter(4));
    back->FixParameter(2, gausspol->GetParameter(5));

    double S = (gauss2->Integral(start, end))/hsum->GetBinWidth(1);
    double B = (back->Integral(start, end))/hsum->GetBinWidth(1);
    cout << "S:     " << S << "         B:     " << B << endl;

    //S ~ Amp * const
    double uS = gausspol->GetParError(0)/gausspol->GetParameter(0);

    double B_err = pow(
        pow(gausspol->GetParError(3) * (end - start), 2)
        + pow(gausspol->GetParError(4) * (pow(end,2) - pow(start,2))/2, 2)
        + pow(gausspol->GetParError(5) * (pow(end,3) - pow(start,3))/3, 2),
        0.5);
    
    double uB = B_err/B;

    cout << "rel uS:    " << uS << "    rel uB:   " << uB << endl;
    cout << "S - uS     " << S - uS*S << "      S + uS   " << S + uS*S << endl;
    cout << "B - uB     " << B - uB*B << "      B + uB   " << B + uB*B << endl << endl;

    double Purity = S/B;
    cout << "Pur:  " << Purity << endl << endl << endl;
    //--------------------------------------------------------------------------------------
    TCanvas *c2 = new TCanvas("c2","",100,10,640,480);
    c2->SetLeftMargin(0.13);\

    //zakres na oko odczytany z wykresu
    TF1* exp = new TF1("exp", "expo", 0, 0.6e-9);
    hexp->Fit(exp, "RQ");
    gPad->Update();
    TPaveStats *ste = (TPaveStats*)hexp->FindObject("stats");
    ste->SetX1NDC(0.62);
    ste->SetX2NDC(0.9);
    ste->SetY1NDC(0.68);
    ste->SetY2NDC(0.9);
    ste->SetTextSize(0.04);
    TLegend *leg2 = new TLegend(0.7,0.54,0.9,0.66);
    leg2->AddEntry(hexp, "Data", "ep");
    leg2->AddEntry(exp, "Fit exp", "l");
    leg2->SetBorderSize(0);
    leg2->Draw();
    
    double tau = -1 / exp->GetParameter(1);
    double utau = exp->GetParError(1)*tau;
    
    cout << "Mean life time:    " << tau << endl;
    cout << "Tau error:         " << exp->GetParError(1)*tau*tau << endl;
    cout << "rel uTau:          " << utau << endl;
    cout << "Tau - uTau         " << tau - utau*tau << "    Tau + uTau   " << tau + utau*tau << endl;
    cout << "Tau_{obs} - Tau_{exp}:                   " << tau - Mean_life << endl;
    cout << "(Tau_{obs} - Tau_{exp}) / Tau_{obs}:     " << (tau - Mean_life)/tau << endl << endl;
}
