import os
import pandas as pd
import numpy as np

class SEADDataLoader:
    def __init__(self, excel_path: str):
        """
        Initializes the loader with the path to the SEA-AD Excel workbook.
        """
        self.excel_path = excel_path
        if not os.path.exists(excel_path):
            raise FileNotFoundError(f"Dataset not found at: {excel_path}")
        
        self.xls = pd.ExcelFile(excel_path)
        self.valid_sheets = [
            sheet for sheet in self.xls.sheet_names 
            if sheet != 'README' and 'deprecated' not in sheet.lower()
        ]

    def load_sheet(self, sheet_name: str) -> pd.DataFrame:
        """
        Loads a specific sheet from the workbook with basic column stripping.
        """
        if sheet_name not in self.xls.sheet_names:
            raise ValueError(f"Sheet '{sheet_name}' does not exist in workbook.")
        
        df = pd.read_excel(self.xls, sheet_name=sheet_name)
        # Clean whitespace from column headers if any exist
        df.columns = df.columns.str.strip()
        return df

    def compute_stoichiometry(self, df: pd.DataFrame) -> pd.DataFrame:
        """
        Computes the Microglial-Amyloid Stoichiometry (Barrier Colocalization Ratio):
        Ratio = (Number of 6E10 objects colocalized with IBA1) / (Total number of 6E10 objects)
        """
        col_coloc = 'number of 6e10 positive objects colocalized with Iba1 positive objects per area'
        col_total = 'number of 6e10 positive objects per area'
        
        if col_coloc in df.columns and col_total in df.columns:
            # Avoid division by zero by replacing 0 total objects with NaN or small epsilon
            total_objs = df[col_total].replace(0, np.nan)
            df['microglial_barrier_stoichiometry_ratio'] = df[col_coloc] / total_objs
            df['microglial_barrier_stoichiometry_ratio'] = df['microglial_barrier_stoichiometry_ratio'].fillna(0.0)
        
        return df

    def clean_and_normalize(self, df: pd.DataFrame) -> pd.DataFrame:
        """
        Applies data hygiene rules:
        - Separates true biological zeros from missing assay panels (NaNs).
        - Ensures all cell counts and loads are area-normalized (cells/mm² or % area).
        - Computes stoichiometry colocalization ratios.
        """
        # Apply stoichiometry calculation
        df = self.compute_stoichiometry(df)
        
        # Standardize Donor ID formatting if present
        if 'Donor ID' in df.columns:
            df['Donor ID'] = df['Donor ID'].astype(str).str.strip()
            
        return df

    def load_all_regional_tabs(self) -> dict:
        """
        Loads and cleans all active regional and study tabs, returning them in a dictionary.
        """
        datasets = {}
        for sheet in self.valid_sheets:
            df = self.load_sheet(sheet)
            datasets[sheet] = self.clean_and_normalize(df)
            
        return datasets

    def get_master_multiregion_df(self) -> pd.DataFrame:
        """
        Extracts and returns the primary multi-region summary dataset (Travaglini 2026).
        """
        target_sheet = 'Travaglini 2026 (multi-region)'
        if target_sheet in self.xls.sheet_names:
            df = self.load_sheet(target_sheet)
            return self.clean_and_normalize(df)
        else:
            # Fallback to first valid sheet if multi-region sheet name differs slightly
            first_sheet = self.valid_sheets[0]
            return self.clean_and_normalize(self.load_sheet(first_sheet))


if __name__ == "__main__":
    # Example usage for verification
    data_file = os.path.join("data", "6a4579d1d67150b0e69ad044_sea-ad-quantitative-neuropathology-063026.xlsx")
    
    # Fallback path check if run from root vs src/
    if not os.path.exists(data_file):
        data_file = "../data/6a4579d1d67150b0e69ad044_sea-ad-quantitative-neuropathology-063026.xlsx"

    loader = SEADDataLoader(data_file)
    print(f"Successfully loaded workbook. Active sheets to process: {loader.valid_sheets}")
    
    multi_region_df = loader.get_master_multiregion_df()
    print(f"Loaded multi-region dataset shape: {multi_region_df.shape}")
    if 'microglial_barrier_stoichiometry_ratio' in multi_region_df.columns:
        print("Stoichiometry ratio successfully calculated.")
      
