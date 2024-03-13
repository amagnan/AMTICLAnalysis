#include <algorithm>
#include <iomanip>
#include <stdlib.h>
#include <iostream>
#include <fstream>

#include "TCanvas.h"
#include "TPad.h"
#include "TFile.h"
#include "TChain.h"
#include "TTree.h"
#include "TH1F.h"
#include "TF1.h"
#include "TH1D.h"
#include "TH2F.h"
#include "TLatex.h"
#include "TLine.h"
#include "TStyle.h"
#include "TLegend.h"
#include "TProfile.h"
#include "TLatex.h"
#include "TGraphErrors.h"
#include "TGraphAsymmErrors.h"
#include "TGaxis.h"
#include "TString.h"

#include "globalVars.h"

struct myTSsort{
  double E;
  unsigned iter;
  unsigned idx;  
};

bool compareTS(const myTSsort & lhs,const myTSsort & rhs){
  return lhs.E > rhs.E;
};


void fillRecoTree(std::string filePath,
		  const unsigned iR,
		  const std::string pteta,
		  const bool doDebug = false){

  SetTdrStyle();

  std::string partName = iR<4? "#gamma" : iR<8 ? "#pi^{#pm}" : "e^{#pm}";

  std::ostringstream lPlotDir;
  lPlotDir << filePath << "/Reco/" << pteta << "/";
  if (doDebug) lPlotDir << "Debug";
  
  if (system(("mkdir -p "+lPlotDir.str()).c_str())){
    std::cout << " -- Cannot create output dir..." << lPlotDir.str() << std::endl;
    system(("echo \"-- return value \"$?"));
    return;
  }

  TFile *fout = 0;
  fout = TFile::Open((lPlotDir.str()+"/RecoTree_"+regShort[iR]+".root").c_str(),"RECREATE");
  if (!fout) return;
  

  const unsigned nL = 49;//layers
  const unsigned nLEE = 28;//layers

  fout->cd();
  TTree *newTree = new TTree("RecoTree","Tree with reco info");
  double eTotAllLC3;
  double eTotSimLC3;
  double nAllLC3;
  double eTotAllLC2;
  double eTotSimLC2;
  double nAllLC2;
  double eTotAllLC1;
  double nAllLC1;
  double eTotAllLC3_ECAL;
  double eTotAllLC3_FHCAL;
  double eTotAllLC3_BHCAL;
  double eTotAllLC2_ECAL;
  double eTotAllLC2_FHCAL;
  double eTotAllLC2_BHCAL;
  double eTotSimLC2_ECAL;
  double eTotSimLC2_FHCAL;
  double eTotSimLC2_BHCAL;

  const unsigned nIter = 4;
  //std::string iters[nIter] = {"Sim","TrkEM","EM","Trk","HAD","EMAM","HADAM"};
  std::string iters[nIter] = {"SimFromCP","Merge","CLUE3DHigh","CLUE3DLow"};

  unsigned nSel[nIter];
  double sel_energy[nIter];
  double sel_energy_ECAL[nIter];
  double sel_energy_FHCAL[nIter];
  double sel_energy_BHCAL[nIter];
  double sumts_energy[nIter];
  unsigned sumts_firstL[nIter];
  unsigned sumts_lastL[nIter];
  unsigned nSel_dRcut[nIter];
  double sel_energy_dRcut[nIter];
  double maxwDeltaR[nL];
  double maxwDeltaRseed[nL];
  double maxDeltaR[nL];
  double maxDeltaRseed[nL];
  
  newTree->Branch("eTotSimLC3",&eTotSimLC3);
  newTree->Branch("eTotSimLC2",&eTotSimLC2);
  newTree->Branch("eTotSimLC2_ECAL",&eTotSimLC2_ECAL);
  newTree->Branch("eTotSimLC2_FHCAL",&eTotSimLC2_FHCAL);
  newTree->Branch("eTotSimLC2_BHCAL",&eTotSimLC2_BHCAL);
  newTree->Branch("eTotAllLC3_ECAL",&eTotAllLC3_ECAL);
  newTree->Branch("eTotAllLC3_FHCAL",&eTotAllLC3_FHCAL);
  newTree->Branch("eTotAllLC3_BHCAL",&eTotAllLC3_BHCAL);
  newTree->Branch("eTotAllLC2_ECAL",&eTotAllLC2_ECAL);
  newTree->Branch("eTotAllLC2_FHCAL",&eTotAllLC2_FHCAL);
  newTree->Branch("eTotAllLC2_BHCAL",&eTotAllLC2_BHCAL);
  newTree->Branch("eTotAllLC1",&eTotAllLC1);
  newTree->Branch("eTotAllLC2",&eTotAllLC2);
  newTree->Branch("eTotAllLC3",&eTotAllLC3);
  newTree->Branch("nAllLC1",&nAllLC1);
  newTree->Branch("nAllLC2",&nAllLC2);
  newTree->Branch("nAllLC3",&nAllLC3);

  for (unsigned iL(0); iL<nL;++iL){
    std::ostringstream lName;
    lName << "maxwDeltaR_" << iL+1;
    newTree->Branch(lName.str().c_str(),&maxwDeltaR[iL]);
    lName.str("");
    lName << "maxwDeltaRseed_" << iL+1;
    newTree->Branch(lName.str().c_str(),&maxwDeltaRseed[iL]);
    lName.str("");
    lName << "maxDeltaR_" << iL+1;
    newTree->Branch(lName.str().c_str(),&maxDeltaR[iL]);
    lName.str("");
    lName << "maxDeltaRseed_" << iL+1;
    newTree->Branch(lName.str().c_str(),&maxDeltaRseed[iL]);
  }
  
  TChain *tree[nIter];
  TChain *treeLC = new TChain("ticlTree/treeLC");
  
  for (unsigned iC(0); iC<nIter;++iC){
    tree[iC] = 0;
    std::ostringstream lName;
    lName << "nTS_" << iters[iC];
    newTree->Branch(lName.str().c_str(),&nSel[iC]);
    lName.str("");
    lName << "sumlc_energy_" << iters[iC];
    newTree->Branch(lName.str().c_str(),&sel_energy[iC]); 
    lName.str("");
    lName << "sumlc_energy_ECAL_" << iters[iC];
    newTree->Branch(lName.str().c_str(),&sel_energy_ECAL[iC]); 
    lName.str("");
    lName << "sumlc_energy_FHCAL_" << iters[iC];
    newTree->Branch(lName.str().c_str(),&sel_energy_FHCAL[iC]); 
    lName.str("");
    lName << "sumlc_energy_BHCAL_" << iters[iC];
    newTree->Branch(lName.str().c_str(),&sel_energy_BHCAL[iC]); 
    lName.str("");
    lName << "sumts_energy_" << iters[iC];
    newTree->Branch(lName.str().c_str(),&sumts_energy[iC]); 
    lName.str("");
    lName << "sumts_lastL_" << iters[iC];
    newTree->Branch(lName.str().c_str(),&sumts_lastL[iC]); 
    lName.str("");
    lName << "sumts_firstL_" << iters[iC];
    newTree->Branch(lName.str().c_str(),&sumts_firstL[iC]); 
    lName.str("");
    lName << "nTS_dRcut_" << iters[iC];
    newTree->Branch(lName.str().c_str(),&nSel_dRcut[iC]);
    lName.str("");
    lName << "sumlc_energy_dRcut_" << iters[iC];
    newTree->Branch(lName.str().c_str(),&sel_energy_dRcut[iC]); 
    tree[iC] = new TChain(("ticlTree/TSTree_"+iters[iC]).c_str());

    const unsigned nRuns = 20;
    for (unsigned iRun(0); iRun<nRuns; ++iRun){
      std::ostringstream label;
      label << filePath << "/" << reg[iR] << "/";
      label << "step3ticl_" << pteta << "_run" << iRun << "_FlatTracksters.root";
      tree[iC]->AddFile(label.str().c_str());
      if (iC==0) treeLC->AddFile(label.str().c_str());
    }
    if (!tree[iC]) return;
  }//loop on iters
  
  
  //E[iR] = ptval[ipt]*cosh(etaval[ieta]/10.);
  
  if (!treeLC) return;
  
  unsigned nPhotons = treeLC->GetEntries();
  std::cout << " -- Number of particles: " << nPhotons << std::endl;

  TBranch        *b_nAllLC;
  TBranch        *b_all_lc_energy;
  TBranch        *b_all_lc_z;
  TBranch        *b_all_lc_seedEta;
  TBranch        *b_all_lc_seedPhi;
  TBranch        *b_all_lc_layer;
  TBranch        *b_all_lc_nrechits;
  TBranch        *b_all_lc_isSi;
  TBranch        *b_all_lc_mult;

  Int_t           nAllLC = 0;
  vector<double>  *all_lc_energy = 0;
  vector<double>  *all_lc_z = 0;
  vector<double>  *all_lc_seedEta = 0;
  vector<double>  *all_lc_seedPhi = 0;
  vector<int>     *all_lc_layer = 0;
  vector<int>     *all_lc_nrechits = 0;
  vector<int>     *all_lc_isSi = 0;
  vector<int>     *all_lc_mult = 0;

  treeLC->SetBranchAddress("nAllLC", &nAllLC, &b_nAllLC);
  treeLC->SetBranchAddress("all_lc_energy", &all_lc_energy, &b_all_lc_energy);
  treeLC->SetBranchAddress("all_lc_z", &all_lc_z, &b_all_lc_z);
  treeLC->SetBranchAddress("all_lc_seedEta", &all_lc_seedEta, &b_all_lc_seedEta);
  treeLC->SetBranchAddress("all_lc_seedPhi", &all_lc_seedPhi, &b_all_lc_seedPhi);
  treeLC->SetBranchAddress("all_lc_layer", &all_lc_layer, &b_all_lc_layer);
  treeLC->SetBranchAddress("all_lc_nrechits", &all_lc_nrechits, &b_all_lc_nrechits);
  treeLC->SetBranchAddress("all_lc_isSi", &all_lc_isSi, &b_all_lc_isSi);
  treeLC->SetBranchAddress("all_lc_mult", &all_lc_mult, &b_all_lc_mult);

  TBranch        *b_nCP = 0;
  TBranch        *b_cp_eta = 0;
  TBranch        *b_cp_phi = 0;
  TBranch        *b_cp_energy = 0;

  Int_t           nCP = 0;
  vector<double>        *cp_energy = 0;
  vector<double>        *cp_eta = 0;
  vector<double>        *cp_phi = 0;

  tree[0]->SetBranchAddress("nCP", &nCP, &b_nCP);
  tree[0]->SetBranchAddress("cp_energy", &cp_energy, &b_cp_energy);
  tree[0]->SetBranchAddress("cp_eta", &cp_eta, &b_cp_eta);
  tree[0]->SetBranchAddress("cp_phi", &cp_phi, &b_cp_phi);

  TBranch        *b_nTS[nIter];
  TBranch        *b_ts_energy[nIter];
  TBranch        *b_ts_eta[nIter];
  TBranch        *b_ts_phi[nIter];
  TBranch        *b_ts_firstLayer[nIter];
  TBranch        *b_ts_lastLayer[nIter];
  TBranch        *b_nLC[nIter];
  TBranch        *b_lc_idx[nIter];
  TBranch        *b_lc_TSidx[nIter];
  TBranch        *b_lc_energy[nIter];
  TBranch        *b_lc_seedEta[nIter];
  TBranch        *b_lc_eta[nIter];
  TBranch        *b_lc_seedPhi[nIter];
  TBranch        *b_lc_layer[nIter];
  TBranch        *b_lc_tsMult[nIter];
  TBranch        *b_lc_nrechits[nIter];
  TBranch        *b_lc_isSi[nIter];

  Int_t           nTS[nIter];
  vector<double>        *ts_energy[nIter];
  vector<double>        *ts_eta[nIter];
  vector<double>        *ts_phi[nIter];
  vector<double>        *ts_firstLayer[nIter];
  vector<double>        *ts_lastLayer[nIter];
  Int_t           nLC[nIter];
  vector<double>  *lc_energy[nIter];
  vector<double>  *lc_eta[nIter];
  vector<double>  *lc_seedEta[nIter];
  vector<double>  *lc_seedPhi[nIter];
  vector<int>     *lc_layer[nIter];
  vector<int>     *lc_idx[nIter];
  vector<double>     *lc_tsMult[nIter];
  vector<int>     *lc_TSidx[nIter];
  vector<int>     *lc_nrechits[nIter];
  vector<int>     *lc_isSi[nIter];
    
    
  unsigned nEvtsProb[nIter];
  for (unsigned iC(0); iC<nIter;++iC){
    nEvtsProb[iC] = 0;
    
    b_nTS[iC] = 0;
    b_ts_energy[iC] = 0;
    b_ts_eta[iC] = 0;
    b_ts_phi[iC] = 0;
    b_ts_firstLayer[iC] = 0;
    b_ts_lastLayer[iC] = 0;
    b_nLC[iC] = 0;
    b_lc_idx[iC] = 0;
    b_lc_TSidx[iC] = 0;
    b_lc_energy[iC] = 0;
    b_lc_eta[iC] = 0;
    b_lc_seedEta[iC] = 0;
    b_lc_seedPhi[iC] = 0;
    b_lc_layer[iC] = 0;
    b_lc_tsMult[iC] = 0;
    b_lc_nrechits[iC] = 0;
    b_lc_isSi[iC] = 0;
    
    nTS[iC] = 0;
    ts_energy[iC] = 0;
    ts_eta[iC] = 0;
    ts_phi[iC] = 0;
    ts_firstLayer[iC] = 0;
    ts_lastLayer[iC] = 0;
    nLC[iC] = 0;
    lc_energy[iC] = 0;
    lc_eta[iC] = 0;
    lc_seedEta[iC] = 0;
    lc_seedPhi[iC] = 0;
    lc_layer[iC] = 0;
    lc_idx[iC] = 0;
    lc_tsMult[iC] = 0;
    lc_TSidx[iC] = 0;
    lc_nrechits[iC] = 0;
    lc_isSi[iC] = 0;
    
    tree[iC]->SetBranchAddress("nTS", &nTS[iC], &b_nTS[iC]);
    tree[iC]->SetBranchAddress("ts_energy", &ts_energy[iC], &b_ts_energy[iC]);
    tree[iC]->SetBranchAddress("ts_eta_fromLC", &ts_eta[iC], &b_ts_eta[iC]);
    tree[iC]->SetBranchAddress("ts_phi_fromLC", &ts_phi[iC], &b_ts_phi[iC]);
    tree[iC]->SetBranchAddress("ts_firstLayer", &ts_firstLayer[iC], &b_ts_firstLayer[iC]);
    tree[iC]->SetBranchAddress("ts_lastLayer", &ts_lastLayer[iC], &b_ts_lastLayer[iC]);
    tree[iC]->SetBranchAddress("nLC", &nLC[iC], &b_nLC[iC]);
    tree[iC]->SetBranchAddress("lc_idx", &lc_idx[iC], &b_lc_idx[iC]);
    tree[iC]->SetBranchAddress("lc_TSidx", &lc_TSidx[iC], &b_lc_TSidx[iC]);
    tree[iC]->SetBranchAddress("lc_energy", &lc_energy[iC], &b_lc_energy[iC]);
    tree[iC]->SetBranchAddress("lc_eta", &lc_eta[iC], &b_lc_eta[iC]);
    tree[iC]->SetBranchAddress("lc_seedEta", &lc_seedEta[iC], &b_lc_seedEta[iC]);
    tree[iC]->SetBranchAddress("lc_seedPhi", &lc_seedPhi[iC], &b_lc_seedPhi[iC]);
    tree[iC]->SetBranchAddress("lc_layer", &lc_layer[iC], &b_lc_layer[iC]);
    tree[iC]->SetBranchAddress("lc_tsMult", &lc_tsMult[iC], &b_lc_tsMult[iC]);
    tree[iC]->SetBranchAddress("lc_nrechits", &lc_nrechits[iC], &b_lc_nrechits[iC]);
    tree[iC]->SetBranchAddress("lc_isSi", &lc_isSi[iC], &b_lc_isSi[iC]);
  }
  
  const int nEntries = treeLC->GetEntries();

  
  for (unsigned iE(0); iE < nEntries; ++iE){//loop on entries
    Long64_t ientry = treeLC->LoadTree(iE); 
    if (iE%100==0)
      std::cout << " -- Processing entry " << iE  << " " << ientry << std::endl;
    treeLC->GetEntry(iE);
    
    eTotAllLC1 = 0;
    eTotAllLC2 = 0;
    eTotAllLC3 = 0;
    nAllLC1 = 0;
    nAllLC2 = 0;
    nAllLC3 = 0;
    eTotAllLC3_ECAL = 0;
    eTotAllLC3_FHCAL = 0;
    eTotAllLC3_BHCAL = 0;
    eTotAllLC2_ECAL = 0;
    eTotAllLC2_FHCAL = 0;
    eTotAllLC2_BHCAL = 0;
    
    for (int iLC(0); iLC<nAllLC; ++iLC){
      eTotAllLC1 += (*all_lc_energy)[iLC];
      nAllLC1++;
      unsigned lLay = (*all_lc_layer)[iLC];
      if (((*all_lc_isSi)[iLC]>0 && (*all_lc_nrechits)[iLC]>1) || ((*all_lc_isSi)[iLC]==0)){
	eTotAllLC2 += (*all_lc_energy)[iLC];
	if (lLay<=nLEE) eTotAllLC2_ECAL += (*all_lc_energy)[iLC];
	else if ((*all_lc_isSi)[iLC]>0)  eTotAllLC2_FHCAL += (*all_lc_energy)[iLC];
	else   eTotAllLC2_BHCAL += (*all_lc_energy)[iLC];
	nAllLC2++;
      }
      if ((*all_lc_isSi)[iLC]>0 && (*all_lc_nrechits)[iLC]<3) continue;
      eTotAllLC3 += (*all_lc_energy)[iLC];
      if (lLay<=nLEE) eTotAllLC3_ECAL += (*all_lc_energy)[iLC];
      else if ((*all_lc_isSi)[iLC]>0)  eTotAllLC3_FHCAL += (*all_lc_energy)[iLC];
      else   eTotAllLC3_BHCAL += (*all_lc_energy)[iLC];
      nAllLC3++;
    }
    
    eTotSimLC3 = 0;
    eTotSimLC2 = 0;
    eTotSimLC2_ECAL = 0;
    eTotSimLC2_FHCAL = 0;
    eTotSimLC2_BHCAL = 0;

    for (unsigned iL(0); iL<nL;++iL){
      maxwDeltaR[iL] = 0;
      maxwDeltaRseed[iL] = 0;
      maxDeltaR[iL] = 0;
      maxDeltaRseed[iL] = 0;
    }


    for (unsigned iC(0); iC<nIter;++iC){

      //std::cout << iters[iC] << std::endl;
      tree[iC]->GetEntry(iE);
      
      //sim iter only, get max dR to truth
      if (iC==0){
	for (unsigned iL(0); iL<nL;++iL){
	  double trueR = getZpos(iL)*tan(2*atan(exp(-(*cp_eta)[0])));
	  double eTotLayer = 0;
	  //std::cout << iL << " " << trueR << std::endl;
	  for (int iLC(0); iLC<nLC[0]; ++iLC){
	    unsigned lLay = (*lc_layer[0])[iLC];
	    if (lLay != iL+1) continue;
	    if ((*lc_isSi[0])[iLC]>0 && (*lc_nrechits[0])[iLC]<2) continue;
	    eTotLayer += (*lc_energy[0])[iLC];
	  }
	  if (eTotLayer==0) continue;
	  for (int iLC(0); iLC<nLC[0]; ++iLC){
	    unsigned lLay = (*lc_layer[0])[iLC];
	    if (lLay != iL+1) continue;
	    if ((*lc_isSi[0])[iLC]>0 && (*lc_nrechits[0])[iLC]<2) continue;
	 
	    double lcRseed = getZpos(iL)*tan(2*atan(exp(-(*lc_seedEta[0])[iLC])));
	    double diffTruth = abs(lcRseed-trueR)*(*lc_energy[0])[iLC]/eTotLayer;
	    if (diffTruth> maxDeltaRseed[iL])  maxDeltaRseed[iL] = diffTruth;
	    double lcR = getZpos(iL)*tan(2*atan(exp(-(*lc_eta[0])[iLC])));
	    diffTruth = abs(lcRseed-trueR)*(*lc_energy[0])[iLC]/eTotLayer;
	    if (diffTruth> maxDeltaR[iL])  maxDeltaR[iL] = diffTruth;
	  }

	  maxwDeltaR[iL] = getDEta((*cp_eta)[0],getZpos(iL),maxDeltaR[iL]);
	  maxwDeltaRseed[iL] = getDEta((*cp_eta)[0],getZpos(iL),maxDeltaRseed[iL]);
	}
      }
    
      
      sel_energy[iC] = 0;
      sel_energy_ECAL[iC] = 0;
      sel_energy_FHCAL[iC] = 0;
      sel_energy_BHCAL[iC] = 0;
      sel_energy_dRcut[iC] = 0;
      
      double eProb = 0;
      unsigned nLCprob = 0;
      for (int iLC(0); iLC<nLC[iC]; ++iLC){
	//for Sim iteration: just do 2 RH min in Si....
	unsigned lLay = (*lc_layer[iC])[iLC];
	if (iC==0 && (*lc_isSi[iC])[iLC]>0 && (*lc_nrechits[iC])[iLC]<2) continue;

	double tsMult = (*lc_tsMult[iC])[iLC];
	if (iC==0) {
	  eTotSimLC2 += (*lc_energy[iC])[iLC]/tsMult;
	  if (lLay<=nLEE) eTotSimLC2_ECAL += (*lc_energy[iC])[iLC]/tsMult;
	  else if ((*lc_isSi[iC])[iLC]>0)  eTotSimLC2_FHCAL += (*lc_energy[iC])[iLC]/tsMult;
	  else eTotSimLC2_BHCAL += (*lc_energy[iC])[iLC]/tsMult;	  
	  if ((*lc_isSi[iC])[iLC]>0 && (*lc_nrechits[iC])[iLC]>2) {
	    eTotSimLC3 += (*lc_energy[iC])[iLC]/tsMult;
	  }
	}
	//else if (iC!=0 && (*lc_nrechits[iC])[iLC]<3) {
	//std::cout << " Arf, less than 3 RH !" << std::endl;
	//}
	if (iC>0 && tsMult>nTS[iC]) {
	  eProb += (*lc_energy[iC])[iLC];
	  nLCprob++;
	}

	if (tsMult>0){
	  
	  sel_energy[iC] += (*lc_energy[iC])[iLC]/tsMult;
	  if (lLay<=nLEE) sel_energy_ECAL[iC] += (*lc_energy[iC])[iLC]/tsMult;
	  else if ((*lc_isSi[iC])[iLC]>0)  sel_energy_FHCAL[iC] += (*lc_energy[iC])[iLC]/tsMult;
	  else sel_energy_BHCAL[iC] += (*lc_energy[iC])[iLC]/tsMult;	  
	  
	  double dRtoCP = sqrt(pow(TMath::Abs((*lc_seedEta[iC])[iLC]-(*cp_eta)[0]),2)+pow(deltaPhi((*lc_seedPhi[iC])[iLC],(*cp_phi)[0]),2));
	  if (dRtoCP < 0.4) {
	    sel_energy_dRcut[iC] += (*lc_energy[iC])[iLC]/tsMult;
	  }
	  
	}
	else {
	  std::cout << " -- found 0 multiplicity LC: E = " << (*lc_energy[iC])[iLC]
		    << std::endl;
	}
	//	if ((*lc_nrechits)[iLC]<3) continue;
	//else eTotLC += (*lc_energy)[iLC];
      }//loop on LCs
      if (nLCprob>0){
	if (iters[iC] != "Trk") std::cout << " -- Inconsistency: entry " << iE << " iter " << iters[iC] << " nTS " << nTS[iC] << " nLCprob = " << nLCprob << " eProb = " << eProb << std::endl;
	nEvtsProb[iC]++;
      }

      
      nSel[iC] = 0;
      nSel_dRcut[iC] = 0;
      sumts_energy[iC] = 0;
      sumts_firstL[iC] = 0;
      sumts_lastL[iC] = 0;
      unsigned minL = 60;
      unsigned maxL = 0;
      
      for (int its(0); its<nTS[iC]; ++its){
	nSel[iC]++;
	sumts_energy[iC] += (*ts_energy[iC])[its];
	if ((*ts_lastLayer[iC])[its]>maxL) maxL = (*ts_lastLayer[iC])[its];
	if ((*ts_firstLayer[iC])[its]<minL) minL = (*ts_firstLayer[iC])[its];

	double dRtoCP = sqrt(pow(TMath::Abs((*ts_eta[iC])[its]-(*cp_eta)[0]),2)+pow(deltaPhi((*ts_phi[iC])[its],(*cp_phi)[0]),2));
	if (dRtoCP < 0.4) {
	  nSel_dRcut[iC]++;
	}
      }
      sumts_firstL[iC] = minL;
      sumts_lastL[iC] = maxL;
      //std::cout << iC << " " << nSel[iC] << " " << sel_energy[iC] << std::endl;
    }//loop on iterations 
    
    
    newTree->Fill();
    
    //std::cout << " --- Fill histos " << std::endl;	
    
    //std::cout << " --- End of event " << std::endl;	
    
  }//loop on entries

  
  fout->Write();
  std::cout << " -- Tree " << fout->GetName() << " saved." << std::endl;

  std::cout << " -- Found " ;
  for (unsigned iC(0); iC<nIter;++iC){
    std::cout << iters[iC] << " "
	      << nEvtsProb[iC] << " ";
  }
  std::cout << " problematic events." << std::endl;
  
  treeLC->Delete();
  for (unsigned iC(0); iC<nIter;++iC){
    tree[iC]->Delete();
  }
  
}//fill

int computeRecoVariables(){
  
  bool doDebug = false;

  std::string filePath = "D49";
  
  const unsigned regIdx[2] = {4,10};
  const unsigned nEeta= doDebug ? 2 : 12;
  
  for (unsigned iR=0; iR<2; ++iR){
      
    const unsigned iReg = regIdx[iR];
    std::cout << " -- Processing region " << reg[iReg] << std::endl;
    
    std::string EetaStr[12] = {
      "En30_eta17","En60_eta17","En140_eta17","En280_eta17",
      "En40_eta21","En80_eta21","En200_eta21","En400_eta21",
      "En75_eta27","En150_eta27","En375_eta27","En750_eta27",
    };
    
    for (unsigned ip(0); ip<nEeta; ++ip){  
      if (regIdx[iR]==4 && ip%4==0) continue;
      std::cout << " --- Processing " << EetaStr[ip] << std::endl;
      
      fillRecoTree(filePath,iReg,EetaStr[ip],doDebug);
    }//loop on E-eta points
    
  }//loop on reg
  return 0;
};


