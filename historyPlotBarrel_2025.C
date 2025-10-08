#include <vector>
#include <string.h>
#include <iostream>
#include <cstdio>
#include <cstdlib>
#include "TCanvas.h"
#include "TAxis.h"
#include "TCanvas.h"
#include "TAxis.h"
#include "TFile.h"
#include "TMath.h"
#include "TTree.h"
#include "TChain.h"
#include "TH2D.h"


using namespace TMath;
using namespace std;


std::vector<std::string> blacklist(const char*); 
TGraph * drawViolin(TH2 const &
				, std::string const &, float, Int_t
				, bool
				, bool, bool
				, std::string const &, Int_t, Style_t);

//# ifndef __CINT__
//int main()
void historyPlotBarrel_2025(const char* module="barrel")
{

		// Define the arrays to graph  
		const int YEARS = 10;
		const int NUMPOINTS = 10;
		std::vector<double> _dates;
        _dates.push_back(TDatime(2011,6,1,1,1,1).Convert());
        _dates.push_back(TDatime(2012,4,1,1,1,1).Convert());
        _dates.push_back(TDatime(2012,12,1,1,1,1).Convert());
        _dates.push_back(TDatime(2014,1,1,1,1,1).Convert());
        _dates.push_back(TDatime(2015,1,1,1,1,1).Convert());
        _dates.push_back(TDatime(2016,5,1,1,1,1).Convert());
        _dates.push_back(TDatime(2017,5,1,1,1,1).Convert());
        _dates.push_back(TDatime(2017,9,23,1,1,1).Convert());
        _dates.push_back(TDatime(2018,5,2,1,1,1).Convert());
        _dates.push_back(TDatime(2018,6,14,1,1,1).Convert());
        _dates.push_back(TDatime(2018,12,1,1,1,1).Convert());
        _dates.push_back(TDatime(2022,6,1,1,1,1).Convert());
		_dates.push_back(TDatime(2025,6,1,1,1,1).Convert());
        _dates.push_back(TDatime(2026,6,1,1,1,1).Convert());

 
		float _min_period(_dates[0]);
		for (unsigned int _date = 1 ; _date < _dates.size() ; ++_date)
				if (_dates[_date] - _dates[_date - 1] < _min_period)
						_min_period = _dates[_date] - _dates[_date - 1];

		// Define the histograms to xtract information  

		TH1F* EffsAtWP[YEARS]; 
		TH1F* WPs[YEARS]; 
		TH1F* HV50s[YEARS]; 
		TH2F* _efficiency_2d = new TH2F("Efficiency2D","Efficiency", _dates.size()-1, &_dates[0] ,100,70,102);
//        TH2F* _efficiency_2d = new TH2F("Efficiency2D","Efficiency", _dates.size()-1, &(_dates.at(0)) ,100,70,102);
		//TH2F* _efficiency_2d = new TH2F("Efficiency2D","Efficiency", _dates.size()-1, 0, 1, 100, 70, 102);
		
//		_efficiency_2d->GetXaxis()->Set(_dates.size()-1, &_dates[0]);

		_efficiency_2d->GetXaxis()->SetTimeDisplay(1);
		_efficiency_2d->GetXaxis()->SetTimeFormat("%m/%Y");   // formato mm/YYYY
		_efficiency_2d->GetXaxis()->SetNdivisions(-503);

cout << _dates.size() << endl;


		cout << _dates.size() << endl;

		for (int j = 0; j < YEARS; j++){
				std::stringstream ss;
				ss << j;
				string nameEff = string(module)+"_EffatWP"+ss.str();
				string nameWP = string(module)+"_WP"+ss.str();
				string namehv50 = string(module)+"_hv50"+ss.str();
				EffsAtWP[j] = new TH1F(nameEff.c_str(), "eff wp", 200, 70., 102);
				WPs[j] = new TH1F(nameWP.c_str(), "WPs",200, 9000, 10000 );
				HV50s[j] = new TH1F(namehv50.c_str(), "HV50s", 200, 8600, 9600 );

		}


		//Define the vector to fill the histograms  
		vector<double>  effwp1, effwp2II, effwp2I, effwp5, effwp6, effwp7, effwp8, effwp9;
		vector<double>  wp1, wp2II, wp2I, wp5, wp6, wp7, wp8, wp9;
		vector<string> Roll1, Roll2I; 
		vector<string> Roll2II,Roll6; 

		vector<string> removedRolls; 
		//removedRolls = blacklist("blacklist_global_NonIn2011_2017b.txt"); 
		//removedRolls = blacklist("blacklist_global_2018.txt"); 
		//removedRolls = blacklist("blacklist_2018.txt"); 
		//removedRolls = blacklist("blacklist_global_reRun2017.txt"); 
        //removedRolls = blacklist("blacklist_global_2022.txt");
		removedRolls = blacklist("blacklist2022_fix.txt");
		bool matchRolls=false; 

		// add the years for the comparison 
		std::vector<int> samples;
		if (strcmp(module,"barrel")==0){
				samples.push_back(2011);
				samples.push_back(20121);
				samples.push_back(20122);
				samples.push_back(2016);
				samples.push_back(20171);
				samples.push_back(20172);
				samples.push_back(20181);
				samples.push_back(20182);
				samples.push_back(2022);
				samples.push_back(2025);		
		}   
		else{
				samples.push_back(-2011);
				samples.push_back(-20121);
				samples.push_back(-20122);
				samples.push_back(-2016);
				samples.push_back(-20171);
				samples.push_back(-20172);
				samples.push_back(-20181);
				samples.push_back(-20182);
				samples.push_back(-2022);
				samples.push_back(-2025);    
		}


		Char_t   RollName[38];
		Double_t WorkingPoint;
		Double_t slope50, emax, hv50, chi2, EffWP, clsWP, chi2cls;
		//Double_t emaxErr, slopeErr, hv50Err;
		//Double_t slope;



		//--- Get the data  
		std::string nameFile = string(module)+"_summary2018_"; 
		std::vector<int>::const_iterator Sample;
		if (int(samples.size())!=YEARS){std::cout<<" the years and the size of the array doesnt match, Please check!";return;}   
		int numYear=0; 
		for (Sample = samples.begin(); Sample != samples.end(); Sample++) {
				Int_t nrolls=0; 

				std::stringstream s; 
				std::string strY;
				Int_t nevents = 0;
				if ((*Sample)< 0){ s << (*Sample)*(-1); strY = s.str();}
				else  {s << (*Sample); strY = s.str();}
				TChain *ch = new TChain("filtered");
				cout<< nameFile+strY+".root" <<endl;				
				ch->Add((nameFile+strY+".root/filtered").c_str());
				TTree *filtered = (TTree*)ch;

				cout<<" Entries : " << filtered->GetEntries()<<endl;
				Long64_t nentries = filtered->GetEntries();
				filtered->SetBranchAddress("RollName", &RollName);
				filtered->SetBranchAddress("WorkingPoint", &WorkingPoint);
				filtered->SetBranchAddress("hv50", &hv50);
				filtered->SetBranchAddress("EffWP", &EffWP);
				for(Long64_t i=0;i<nentries;i++){
						filtered->GetEntry(i);
						std::string chamber = RollName; 
						matchRolls=false;  
                        if ((chamber).find("RB3")!= std::string::npos || (chamber).find("RB4")!= std::string::npos )continue;
						//if ((chamber).find("W+")== std::string::npos || (chamber).find("W-")== std::string::npos )continue;

						for (size_t l=0; l < removedRolls.size();l++){	
								if (chamber==removedRolls.at(l))matchRolls = true;
								else continue; 
						}
						if(matchRolls)continue; 	   

						EffsAtWP[numYear]->Fill(EffWP);       
						WPs[numYear]->Fill(1000*WorkingPoint);       
						HV50s[numYear]->Fill(1000*hv50);       
						if (numYear==0) _efficiency_2d->Fill(_dates[numYear],EffWP); 
						else if (numYear==1) _efficiency_2d->Fill(_dates[numYear],EffWP); 
						else if (numYear==2) _efficiency_2d->Fill(_dates[numYear],EffWP); 
						else if (numYear==3) _efficiency_2d->Fill(_dates[numYear+2],EffWP); 
						else if (numYear==4) _efficiency_2d->Fill(_dates[numYear+2],EffWP); 
						else if (numYear==5) _efficiency_2d->Fill(_dates[numYear+2],EffWP); 
						else if (numYear==6) _efficiency_2d->Fill(_dates[numYear+2],EffWP); 
						else if (numYear==7) _efficiency_2d->Fill(_dates[numYear+2],EffWP);
						else if (numYear==8) _efficiency_2d->Fill(_dates[numYear+3],EffWP);
                        else if (numYear==9) _efficiency_2d->Fill(_dates[numYear+3],EffWP);  
 
						//else if (numYear==8) _efficiency_2d->Fill(,EffWP);
						nrolls++;    
				}
				cout << "Entries after->  "<< nrolls <<std::endl;  
				numYear++;
				cout << "Dates.size() = " << _dates.size() << endl;
				
				for(int i=0;i<_dates.size();i++){cout << _dates[i];} 
		}
		// Filling the arrays 
		/*for(int i=0; i<effwp1.size();i++) _efficiency_2d->Fill(_dates[0],effwp1.at(i));
		  for(int i=0; i<effwp2I.size();i++) _efficiency_2d->Fill(_dates[1],effwp2I.at(i));
		  for(int i=0; i<effwp2II.size();i++) _efficiency_2d->Fill(_dates[2],effwp2II.at(i));
		  for(int i=0; i<effwp6.size();i++) _efficiency_2d->Fill(_dates[5],effwp6.at(i));
		  for(int i=0; i<effwp7.size();i++) _efficiency_2d->Fill(_dates[6],effwp7.at(i));
		  */
		/*     *(yEff)= heffwp1->GetMean()+1;
		 *(yEfferr)= (heffwp1->GetStdDev());
		 *(yEff+1)= heffwp2I->GetMean();
		 *(yEfferr+1)= (heffwp2I->GetStdDev());
		 *(yEff+2)= heffwp2II->GetMean();
		 *(yEfferr+2)= (heffwp2II->GetStdDev());
		 *(yEff+3)= heffwp6->GetMean();
		 *(yEfferr+3)= (heffwp6->GetStdDev());
		 *(yEff+4)= heffwp7->GetMean();
		 *(yEfferr+4)= (heffwp7->GetStdDev());

		 *(yWP)= hwp1->GetMean();
		 *(yWPerr)= (hwp1->GetStdDev());
		 *(yWP+1)= hwp2I->GetMean();
		 *(yWPerr+1)= (hwp2I->GetStdDev());
		 *(yWP+2)= hwp2II->GetMean();
		 *(yWPerr+2)= (hwp2II->GetStdDev());
		 *(yWP+3)= hwp6->GetMean();
		 *(yWPerr+3)= (hwp6->GetStdDev());
		 *(yWP+4)= hwp7->GetMean();
		 *(yWPerr+4)= (hwp7->GetStdDev());
		//hhv507->Draw();
		*/ 
		//heffwp->Set
		// +++ D R A W  T H E  G R A P H S  
		//
		//

		std::string output_pdf_("HVScanSummaryBarrel.pdf");
		gROOT->SetStyle("Modern");

		TCanvas _dummy_canvas("DummyCanvas");
		{
				std::string _output_pdf = output_pdf_ + "[";
				_dummy_canvas.Print(_output_pdf.c_str());
		}

		//    TText _title(0.15, 0.91, "RPC Barrel Efficiency");
		//TText _title(0.15, 0.93, "RPC Barrel Efficiency");
		//_title.SetNDC();
		//_title.SetTextSize(0.04);
		//_title.SetTextAlign(11);

		/*
		   TText _title_note(0.84, 0.89, "CMS Preliminary");
		   _title_note.SetNDC();
		   _title_note.SetTextSize(0.03);
		   _title_note.SetTextAlign(33);
		   */
		///////////////////////////////

		TText _title_note(0.15, 0.94, "CMS");
        _title_note.SetNDC();
        _title_note.SetTextAlign(13);
        _title_note.SetTextSize(0.04);
        _title_note.SetTextFont(61);

        TText _title_note1(0.21, 0.94, "Preliminary");
        _title_note1.SetNDC();
        _title_note1.SetTextAlign(13);
        _title_note1.SetTextSize(0.04);
        _title_note1.SetTextFont(52);



/*		TText _title_note2(0.47,0.71,"Data 2016");
		_title_note2.SetNDC();
		_title_note2.SetTextAlign(13);
		_title_note2.SetTextFont(52);
		_title_note2.SetTextSize(0.04);*/

		TLatex _title_note3(0.85,0.91,"#sqrt{s} = 13.6 TeV");
		_title_note3.SetNDC();
		_title_note3.SetTextAlign(31);
		_title_note3.SetTextFont(52);
		_title_note3.SetTextSize(0.038);

		//////////////////

		TCanvas _canvas("BarrelEfficiency");
		_canvas.SetTicks(0, 0);
		_canvas.SetLeftMargin(.15);
		_canvas.SetRightMargin(.15);


		TH2F * _histogram = new TH2F("histogram", "", _dates.size() - 1, TDatime(2011,1,15,1,1,1).Convert(), TDatime(2025,12,15,1,1,1).Convert(), 100,70,102);
		//TH2F * _histogram = new TH2F("histogram", "", _dates.size() - 1, TDatime(2011,1,15,1,1,1).Convert(), TDatime(2018,1,15,1,1,1).Convert(), 50,70,102);
		_histogram->GetXaxis()->SetTimeDisplay(1);
		_histogram->GetXaxis()->SetTimeFormat("%m/%Y");
		_histogram->GetXaxis()->SetTimeOffset(0);
		_histogram->GetXaxis()->SetRangeUser(TDatime(2011,1,15,1,1,1).Convert(), TDatime(2025,12,15,1,1,1).Convert());
		_histogram->GetXaxis()->SetNdivisions(15,0,0,false);
		_histogram->GetXaxis()->SetTitle("Date (month/year)");
		_histogram->GetYaxis()->SetTitle("Barrel Efficiency at Working Point (%)");
		_histogram->GetXaxis()->SetLabelOffset(.02);
		_histogram->GetXaxis()->SetTitleOffset(1.5);
		_histogram->GetXaxis()->SetLabelSize(.018);
		_histogram->GetXaxis()->SetTitleSize(.03);
		_histogram->GetYaxis()->SetLabelSize(.03);
		_histogram->GetYaxis()->SetTitleSize(.03);
		_histogram->SetStats(0);
		_histogram->SetMinimum(70);
		_histogram->SetMaximum(100);
		_histogram->Draw();
		std::cout << __LINE__ << std::endl;  


		_efficiency_2d->SetLineWidth(2);
		_efficiency_2d->SetLineColor(TColor::GetColor("#ffffff"));
		_efficiency_2d->SetFillColor(TColor::GetColor("#729fcf"));
		_efficiency_2d->SetMarkerStyle(20);
		_efficiency_2d->SetMarkerSize(.5);
		_efficiency_2d->SetMarkerColor(TColor::GetColor("#204a87"));
		std::cout << __LINE__ << std::endl;

		TGraph * _efficiencies = drawViolin(*_efficiency_2d, "", _min_period, -1., false, true, true, "", -1,  20);
		//TExec *ex = new TExec("ex","drawtext();");
		//_efficiencies->GetListOfFunctions()->Add(ex);
		std::cout << __LINE__ << std::endl;
		_canvas.cd();
		TPad * _rhs = new TPad("rhs","",0,0,1,1);
		_rhs->SetLeftMargin(.15);
		_rhs->SetRightMargin(.15);
		_rhs->SetFrameFillStyle(4000);
		_rhs->SetFillStyle(4000);
		_rhs->SetFillColor(0);
		_rhs->Draw();
		_rhs->cd();
		TH1F * _histogram_rhs = new TH1F("histogram_rhs", "", 1, TDatime(2011,1,15,1,1,1).Convert(), TDatime(2025,12,15,1,1,1).Convert());
		_histogram_rhs->GetXaxis()->SetLabelSize(.018);
		_histogram_rhs->GetXaxis()->SetTimeDisplay(1);
		_histogram_rhs->GetXaxis()->SetTimeOffset(0);
		_histogram_rhs->GetXaxis()->SetLabelOffset(100);
		_histogram_rhs->GetXaxis()->SetRangeUser(TDatime(2011,1,15,1,1,1).Convert(), TDatime(2025,12,15,1,1,1).Convert());
		_histogram_rhs->GetXaxis()->SetNdivisions(15,0,0,false);
		_histogram_rhs->GetYaxis()->SetTitle("Voltage (V)");
		_histogram_rhs->GetYaxis()->SetTitleOffset(1.5);
		_histogram_rhs->GetYaxis()->SetLabelSize(.03);
		_histogram_rhs->GetYaxis()->SetTitleSize(.03);
		_histogram_rhs->SetStats(0);
		_histogram_rhs->SetMinimum(8800);
		_histogram_rhs->SetMaximum(9700);
		_histogram_rhs->Draw("Y+");
		TGraphErrors * _working_points = new TGraphErrors(4);
		_working_points->SetName("");
		_working_points->SetTitle("Barrel Working Point");
		_working_points->SetMarkerColor(TColor::GetColor("#a40000"));
		_working_points->SetMarkerSize(1);
		_working_points->SetMarkerStyle(21);
		_working_points->SetFillColor(0);
		_working_points->SetLineColor(TColor::GetColor("#a40000"));

		_working_points->SetPoint(0,_dates[0], WPs[0]->GetMean());
		_working_points->SetPointError(0,0, WPs[0]->GetStdDev());
		_working_points->SetPoint(1,_dates[1],WPs[1]->GetMean());
		_working_points->SetPointError(1,0, WPs[1]->GetStdDev());
		_working_points->SetPoint(2,_dates[2], WPs[2]->GetMean());
		_working_points->SetPointError(2,0, WPs[2]->GetStdDev());
		_working_points->SetPoint(3,_dates[5],WPs[3]->GetMean());
		_working_points->SetPointError(3,0, WPs[3]->GetStdDev());
		_working_points->SetPoint(4,_dates[6], WPs[4]->GetMean());
		_working_points->SetPointError(4,0, WPs[4]->GetStdDev());
		_working_points->SetPoint(5,_dates[7], WPs[5]->GetMean());
		_working_points->SetPointError(5,0, WPs[5]->GetStdDev());
		_working_points->SetPoint(6,_dates[8], WPs[6]->GetMean());
		_working_points->SetPointError(6,0, WPs[6]->GetStdDev());
		_working_points->SetPoint(7,_dates[9], WPs[7]->GetMean());
		_working_points->SetPointError(7,0, WPs[7]->GetStdDev());
		_working_points->SetPoint(8,_dates[11], WPs[8]->GetMean());
		_working_points->SetPointError(8,0, WPs[8]->GetStdDev());
		_working_points->SetPoint(9,_dates[12], WPs[9]->GetMean());
        _working_points->SetPointError(9,0, WPs[9]->GetStdDev());
	
	
		for(int j=0; j<10;j++) cout << "dates " << _dates[j]-3600*24*15 <<endl;

		_working_points->Draw("same p");

		TGraphErrors * _hv50 = new TGraphErrors(4);
		_hv50->SetName("");
		_hv50->SetTitle("Barrel Voltage at 50% Efficiency");
		_hv50->SetMarkerColor(TColor::GetColor("#cf45d0"));
		_hv50->SetMarkerSize(1);
		_hv50->SetMarkerStyle(22);
		_hv50->SetFillColor(0);
		_hv50->SetLineColor(TColor::GetColor("#cf45d0"));

		_hv50->SetPoint(0,_dates[0], HV50s[0]->GetMean());
		_hv50->SetPointError(0,0, HV50s[0]->GetStdDev() );
		_hv50->SetPoint(1,_dates[1], HV50s[1]->GetMean() );
		_hv50->SetPointError(1,0, HV50s[1]->GetStdDev() );
		_hv50->SetPoint(2,_dates[2], HV50s[2]->GetMean());
		_hv50->SetPointError(2,0, HV50s[2]->GetStdDev());
		_hv50->SetPoint(3,_dates[5],HV50s[3]->GetMean() );
		_hv50->SetPointError(3,0, HV50s[3]->GetStdDev());
		_hv50->SetPoint(4,_dates[6], HV50s[4]->GetMean());
		_hv50->SetPointError(4,0, HV50s[4]->GetStdDev());
		_hv50->SetPoint(5,_dates[7], HV50s[5]->GetMean());
		_hv50->SetPointError(5,0, HV50s[5]->GetStdDev());
		_hv50->SetPoint(6,_dates[8], HV50s[6]->GetMean());
		_hv50->SetPointError(6,0, HV50s[6]->GetStdDev());
		_hv50->SetPoint(7,_dates[9], HV50s[7]->GetMean());
		_hv50->SetPointError(7,0, HV50s[7]->GetStdDev());
		_hv50->SetPoint(8,_dates[11], HV50s[8]->GetMean());
		_hv50->SetPointError(8,0, HV50s[8]->GetStdDev());
		_hv50->SetPoint(9,_dates[12], HV50s[9]->GetMean());
        _hv50->SetPointError(9,0, HV50s[9]->GetStdDev());



		_hv50->Draw("same p");

		cout << "Working points (2025)" << endl;
		cout << "2011 "    <<  WPs[0]->GetMean() << " +/- " <<  WPs[0]->GetStdDev()<< endl;  
		cout << "2012a "   <<  WPs[1]->GetMean() << " +/- " <<  WPs[1]->GetStdDev()<< endl;  
		cout << "2012b "   <<  WPs[2]->GetMean() << " +/- " <<  WPs[2]->GetStdDev()<< endl;  
		cout << "2016 "    <<  WPs[3]->GetMean() << " +/- " <<  WPs[3]->GetStdDev()<< endl;  
		cout << "2017a "   <<  WPs[4]->GetMean() << " +/- " <<  WPs[4]->GetStdDev()<< endl;  
		cout << "2017b "   <<  WPs[5]->GetMean() << " +/- " <<  WPs[5]->GetStdDev()<< endl;  
		cout << "2018a "   <<  WPs[6]->GetMean() << " +/- " <<  WPs[6]->GetStdDev()<< endl;  
		cout << "2018b "   <<  WPs[7]->GetMean() << " +/- " <<  WPs[7]->GetStdDev()<< endl;  
		cout << "2022 "   <<  WPs[8]->GetMean() << " +/- " <<  WPs[8]->GetStdDev()<< endl;
        cout << "2025 "   <<  WPs[9]->GetMean() << " +/- " <<  WPs[9]->GetStdDev()<< endl;


//		TLegend * _legend = new TLegend(.25, .22, .35, .35);

 	    TLegend * _legend = new TLegend(.17, .15, .27, .275);
	
		_legend->SetBorderSize(0);
		_legend->SetTextSize(0.06);
		_legend->SetFillStyle(0);
		_legend->SetTextSize(0.03);
		TBox * _efficiency_distribution = new TBox();
		_efficiency_distribution->SetFillColor(TColor::GetColor("#729fcf"));
		_efficiency_distribution->SetLineColor(TColor::GetColor("#729fcf"));
		_legend->AddEntry(_efficiency_distribution, "Barrel Efficiency Distribution", "f");
		_legend->AddEntry(_efficiencies);
		_legend->AddEntry(_working_points);
		_legend->AddEntry(_hv50);


		_legend->Draw();

		//_title.Draw();
		_title_note.Draw();
		//rumi
		_title_note1.Draw();
		//_title_note2.Draw();
		_title_note3.Draw();

		_canvas.SaveAs("BarrelHistory.png");
		_canvas.SaveAs("BarrelHistory.root");
		_canvas.SaveAs("/eos/user/e/ealvesco/www/HVScan2025/BarrelHistory.png");
		_canvas.SaveAs("/eos/user/e/ealvesco/www/HVScan2025/BarrelHistory.pdf");
        _canvas.SaveAs("/eos/user/e/ealvesco/www/HVScan2025/BarrelHistory.root");
		_canvas.Print(output_pdf_.c_str());
		_canvas.Draw(); 
		//

		{
				std::string _output_pdf = output_pdf_ + "]";
				_dummy_canvas.Print(_output_pdf.c_str());
				_dummy_canvas.Draw();

		}

		/*

		   Double_t xmin=0, xmax=YEARS, ymin, ymax; 
		//pad->GetUxmin();
		if (module =="endcap" ){ymin = 9200;  ymax = 9800;}
		else { ymin = 9200; ymax = 9800;}
		//create a TCanvas
		TCanvas *c1 = new TCanvas("c1","gerrors2",200,10,700,500);
		TPad *pad = new TPad("pad","",0,0,1,1);  
		pad->Draw();
		pad->cd();
		// draw a frame to define the range
		TH1F *hr = pad->DrawFrame(0.0,30,5.,110);
		TH1F *h = new TH1F("h"," ",YEARS,0,YEARS);
		// PUT THE LABEL AXIS 
		for (i=1;i<=YEARS;i++)
		h->GetXaxis()->SetBinLabel(i,year[i-1]);

		h->SetStats(0);
		h->GetXaxis()->SetLabelSize(0.05);
		h->GetYaxis()->SetLabelSize(0.04);
		h->GetYaxis()->SetTickLength(0.02);
		h->SetMaximum(100);
		h->SetMinimum(70);
		h->Draw("text");
		//  DEFINE THE GRAPHS 
		TGraphErrors *gr1 = new TGraphErrors(NUMPOINTS,x,yEff,xerr,yEfferr);
		gr1->SetMarkerColor(4);
		gr1->SetMarkerStyle(21);
		gr1->SetName("gr1");
		gr1->Draw("LP");
		TExec *ex = new TExec("ex","drawtext();");
		gr1->GetListOfFunctions()->Add(ex);

		TGraphErrors *gr2 = new TGraphErrors(NUMPOINTS,x,yWP,xerr,yWPerr);
		gr2->SetMarkerColor(2);
		gr2->SetMarkerStyle(20);
		gr2->SetName("gr2");
		TExec *ex1 = new TExec("ex1","drawtextWP();");
		gr2->GetListOfFunctions()->Add(ex1);
		c1->cd();

		TPad *overlay = new TPad("overlay","",0,0,1,1);
		overlay->SetFillStyle(4000); 
		overlay->SetFillColor(0);
		overlay->SetFrameFillStyle(4000);
		overlay->Draw();
		overlay->cd();
		TH1F *hframe = overlay->DrawFrame(xmin,ymin,xmax,ymax);
		hframe->SetMarkerColor(2);
		hframe->GetYaxis()->SetTitle("eff[%]");
		hframe->GetYaxis()->SetTitleSize(0.04);
		hframe->GetXaxis()->SetLabelOffset(99);
		hframe->GetYaxis()->SetLabelOffset(99);
		hframe->GetYaxis()->SetTitleOffset(1.0);
		hframe->GetYaxis()->SetTickLength(0);
		hframe->GetXaxis()->SetTickLength(0);
		gr2->Draw("LP");
		//Draw an axis on the right side
		TGaxis *axis = new TGaxis(xmax,ymin,xmax, ymax,ymin,ymax,510,"+L");
		axis->SetLineColor(1);
		axis->SetLabelColor(1);
		axis->SetLabelSize(0.035);
		axis->SetTitleSize(0.045);
		axis->SetTitleOffset(1.08);
		axis->SetTickLength(0.02);
		axis->SetTitle("WP [V]");
		axis->Draw();

		Leg = new TLegend(0.2, 0.2, 0.3, 0.3);
		Leg->AddEntry(gr1,"Eff at WP", "lpl");
		Leg->AddEntry(gr2, "WP", "lpl");
		//Leg->SetTextAlign(22);
		//Leg->SetTextSize(TextSize);
		Leg->Draw();  
		if(module=="endcap")c1->SaveAs("historyPlot_EffWP_EndCap.C");
		else c1->SaveAs("historyPlot_EffWP_Barrel.C");
		*/}





void drawtext()
{  
		Int_t i,n;
		Double_t x,y;
		TLatex *l;

		TH1F *h = (TH1F*)gPad->GetListOfPrimitives()->FindObject("h");
		//TGraphErrors *g = (TGraphErrors*)gPad->GetListOfPrimitives()->FindObject("Efficiency2D");
		TGraph *g = (TGraphErrors*)gPad->GetListOfPrimitives()->FindObject("Efficiency2D");
		n = g->GetN();
		//cout << n  << endl; 
		for (i=0; i<n; i++) {
				g->GetPoint(i,x,y);
				l = new TLatex(x,y+.5,Form("%2.2f",y));
				l->SetTextSize(0.03);
				l->SetTextFont(42);
				l->SetTextColor(4);
				l->SetTextAlign(21);
				l->Paint();
		}
}
void drawtextWP()
{  
		Int_t i,n;
		Double_t x,y;
		TLatex *l;

		TH1F *h = (TH1F*)gPad->GetListOfPrimitives()->FindObject("hframe");
		TGraphErrors *g = (TGraphErrors*)gPad->GetListOfPrimitives()->FindObject("gr2");
		n = g->GetN();
		//cout << n  << endl; 
		for (i=0; i<n; i++) {
				g->GetPoint(i,x,y);
				l = new TLatex(x,y+12,Form("%4.0f",y));
				l->SetTextSize(0.03);
				l->SetTextFont(42);
				l->SetTextColor(2);
				l->SetTextAlign(21);
				l->Paint();
		}
}
TGraph * drawViolin(TH2 const & _histo
				, std::string const & _dist_title = "", float _width = -1., Int_t _fill_color = -1
				, bool _center = true
				, bool _plot_mean = true, bool _plot_error = false
				, std::string const & _mean_title = "", Int_t _marker_color = -1, Style_t _marker_style = 20)
{
		TGraph * _means(0);
		TGraphErrors * _errors(0);

		TAxis const & _x_axis(*(_histo.GetXaxis()))
				, & _y_axis(*(_histo.GetYaxis()));

		if (_fill_color < 0)
				_fill_color = TColor::GetColor("#729fcf");

		if (_plot_mean) {
				if (_plot_error) {
						_errors = new TGraphErrors(_x_axis.GetLast() - _x_axis.GetFirst() + 1);
						_means = _errors;
				} else
						_means = new TGraph(_x_axis.GetLast() - _x_axis.GetFirst() + 1);

				std::string _mean_name(_histo.GetName());

				_mean_name += "_mean";
				_means->SetName(_mean_name.c_str());
				std::string _mean_title_out(_mean_title);
				if (_mean_title.empty())
						_mean_title_out = std::string("Barrel Mean ") + _histo.GetTitle();
				_means->SetTitle(_mean_title_out.c_str());

				if (_marker_color == -1)
						_marker_color = TColor::GetColor("#204a87");
				_means->SetMarkerColor(_marker_color);
				_means->SetMarkerSize(1);
				_means->SetMarkerStyle(_marker_style);
				_means->SetFillColor(0);
				if (!_plot_error)
						_means->SetLineColor(0);
				else
						_means->SetLineColor(_marker_color);
		}



		int _x_index(0);
		for (int _x_bin = _x_axis.GetFirst()
						; _x_bin <= _x_axis.GetLast() ; ++_x_bin, ++_x_index) {

				float _pos_x(_center ? _x_axis.GetBinCenter(_x_bin) : _x_axis.GetBinLowEdge(_x_bin))
						, _x_width(_width);
				if (_width < 0.)
						_x_width = _x_axis.GetBinWidth(_x_bin);

				TH1D * _projection = _histo.ProjectionY("_px", _x_bin, _x_bin);
				if (_projection->GetMaximum() != 0) {
						_projection->Scale(_x_width / _projection->GetMaximum());
						float _mean(_projection->GetMean())
								, _stddev(_projection->GetStdDev());

						std::cout << "index " << _x_index << " " <<  _projection->GetMean() << " +/- " <<  _projection->GetStdDev() << std::endl; 
						int _y_index(0), _n_bins(_y_axis.GetLast() - _y_axis.GetFirst() + 1);
						for(int _y_bin = _y_axis.GetFirst()
										; _y_bin <= _y_axis.GetLast() ; ++_y_bin, ++_y_index) {

								float _content = _projection->GetBinContent(_y_bin) * .9;
								if (_content > 0.) {
										float _height = _y_axis.GetBinWidth(_y_bin);
										float _pos_y = _y_axis.GetBinCenter(_y_bin);
										TBox * _box = new TBox(_pos_x - .5 * _content, _pos_y - .5 * _height
														, _pos_x + .5 * _content, _pos_y + .5 * _height);
										_box->SetFillColor(_fill_color);
										_box->Draw("f");
								}
						}

						_means->SetPoint(_x_index, _pos_x, _mean);
						if (_plot_error)
								_errors->SetPointError(_x_index, 0., _stddev);
				}
		}
		cout << "_x_index = " << _x_index << endl;
		cout << "Xaxis nbins  = " << _x_axis.GetNbins() << endl;
		cout << "Loop gives   = " << _x_index << endl;
		_means->Draw("p same");
		return _means;
}

std::vector<std::string> blacklist(const char* filename){
		ifstream infile; 

		infile.open(filename); 
		std::vector<std::string> rolls; 
		while (1){
				std::string name; 
				infile >> name; 
				if (infile.eof())break;
				rolls.push_back(name); 
		}   

		return rolls;  

}
