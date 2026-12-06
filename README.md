# Walmart Weekly Sales Forecasting in R

This capstone analyzes 6,435 weekly sales records across 45 stores and forecasts the next 12 historical weeks. The analysis examines store performance, holiday seasonality, outliers, unemployment, temperature, and CPI.
 
[Download the complete submission ZIP](Walmart_Sales_R_Capstone_Submission.zip), including the charts, diagnostic tables, and all backtest predictions.

- [Capstone report](Walmart_Sales_Capstone.pdf)
- [All 540 store-week forecasts](forecasts_12_weeks.csv)
- [R analysis](walmart_analysis.R)
- [Forecast model comparison](validation_summary.csv)
- [Store-level statistical associations](store_associations.csv)

Store 20 led historical sales and Store 33 ranked last. Thanksgiving and the Friday before Christmas were the strongest recurring calendar events. Three stores had statistically detectable negative unemployment associations after adjustment for multiple comparisons. The seasonal-naive benchmark achieved the lowest aggregate backtest WAPE at 5.62%.

The dataset was obtained from a [public mirror](https://github.com/easonlai/exploratory_data_analysis_retail_sample/blob/main/data/Walmart_Store_sales.csv) matching the capstone's row count and schema. The forecast begins immediately after the historical data ends in October 2012.

Run `Rscript walmart_analysis.R` from the project directory to reproduce the tables and figures. The source uses base R and its bundled packages.
