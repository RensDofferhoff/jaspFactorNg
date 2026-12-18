import QtQuick
import JASP.Module

Description
{
	title		: qsTr("Factor (NeoR)")
	icon		: "analysis-classical-sem.svg"
	description	: qsTr("Explore hidden structure in the data")
	hasWrappers	: false
	preloadData	: false

	Analysis
	{
		title:	qsTr("Number of Factors/Components")
		func:	"numberOfFactors"
	}

	Analysis
	{
		title:	qsTr("Principal Component Analysis")
		func:	"principalComponentAnalysis"
	}

	Analysis
	{
		title:	qsTr("Exploratory Factor Analysis")
		func:	"exploratoryFactorAnalysis"
	}

	Analysis
	{
		title:	qsTr("Confirmatory Factor Analysis")
		func:	"confirmatoryFactorAnalysis"
	}

	Analysis
	{
		title:	qsTr("Latent Class Analysis")
		func:	"latentClassAnalysis"
	}
}
